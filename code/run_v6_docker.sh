#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1

EA_NI="/SP800-90B_EntropyAssessment/cpp/ea_non_iid"
OUT="/work/out"
mkdir -p "$OUT/v6_json_ni" "$OUT/v6_eval_parts"

echo "[1/4] Compiling /work/v6_supp.cpp..."
g++ -O3 -std=c++17 /work/v6_supp.cpp -o /tmp/v6_supp -lcrypto

echo "[2/4] Benchmarking standalone NIST t-Tuple (shared/lrs_test.h + divsufsort) vs standalone PB-tTuple..."
cat << 'EOF' > /tmp/bench_ttuple_apple.cpp
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <climits>
#include <cmath>
#include <cstring>
#include <cassert>
#include <vector>
#include <divsufsort.h>

using std::vector;
static const long double ZALPHA_L = 2.575829303548900384158L;

// Verbatim from /SP800-90B_EntropyAssessment/cpp/shared/lrs_test.h
static void sa2lcp32(const uint8_t text[], long int n, const vector<saidx_t> &sa, vector<saidx_t> &lcp) {
    saidx_t h;
    vector<saidx_t> rank(n + 1, -1);
    lcp[0] = -1;
    lcp[1] = 0;
    for (saidx_t i = 0; i <= (saidx_t)n; i++) rank[sa[i]] = i;
    h = 0;
    for (saidx_t i = 0; i < (saidx_t)n; i++) {
        saidx_t k = rank[i];
        if (k > 1) {
            saidx_t j = sa[k - 1];
            while ((i + h < (saidx_t)n) && (j + h < (saidx_t)n) && (text[i + h] == text[j + h])) h++;
            lcp[k] = h;
        }
        if (h > 0) h--;
    }
}

static void calcSALCP32(const uint8_t text[], long int n, vector<saidx_t> &sa, vector<saidx_t> &lcp) {
    sa[0] = (saidx_t)n;
    int32_t res = divsufsort((const sauchar_t *)text, (saidx_t *)(sa.data() + 1), (saidx_t)n);
    assert(res == 0);
    sa2lcp32(text, n, sa, lcp);
}

static void nist_SAalgs32(const uint8_t text[], long int n, double &t_tuple_res, double &lrs_res, bool do_lrs) {
    vector<saidx_t> sa(n + 1, -1);
    vector<saidx_t> L(n + 2, -1);
    calcSALCP32(text, n, sa, L);
    L.erase(L.begin());
    L[n] = 0;
    long int v = 0;
    for (long int i = 0; i < n; i++) if (L[i] > v) v = L[i];
    vector<saidx_t> Q(v + 1, 1);
    vector<saidx_t> A(v + 2, 0);
    vector<saidx_t> I(v + 3, 0);
    long int j = 0;
    for (long int i = 1; i <= n; i++) {
        long int c = 0;
        if (L[i] < L[i - 1]) {
            saidx_t t = L[i - 1];
            j--;
            while (t > L[i]) {
                if ((j > 0) && (I[j] == t)) {
                    A[I[j]] += A[I[j + 1]];
                    A[I[j + 1]] = 0;
                    j--;
                }
                if (Q[t] >= A[I[j + 1]] + 1) {
                    t = (j > 0) ? I[j] : L[i];
                } else {
                    Q[t--] = A[I[j + 1]] + 1;
                }
            }
            c = A[I[j + 1]];
            A[I[j + 1]] = 0;
        }
        if (L[i] > 0) {
            if ((j < 1) || (I[j] < L[i])) I[++j] = L[i];
            A[I[j]] += c + 1;
        }
    }
    long int u = 1;
    for (; (u <= v) && (Q[u] >= 35); u++);
    long double Pmax = -1.0L;
    for (long int i = 1; i < u; i++) {
        long double curP = ((long double)Q[i]) / ((long double)(n - i + 1));
        long double curPMax = powl(curP, 1.0L / (long double)i);
        if (curPMax > Pmax) Pmax = curPMax;
    }
    if (Pmax > 0.0L) {
        long double pu = Pmax + ZALPHA_L * sqrtl(Pmax * (1.0L - Pmax) / ((long double)(n - 1)));
        if (pu > 1.0L) pu = 1.0L;
        t_tuple_res = (double)(-log2l(pu));
    } else t_tuple_res = -1.0;

    lrs_res = -1.0;
    if (do_lrs && v >= u) {
        vector<uint64_t> S(v + 1, 0);
        memset(A.data(), 0, sizeof(saidx_t) * ((size_t)v + 2));
        for (long int i = 1; i <= n; i++) {
            if ((L[i - 1] >= u) && (L[i] < L[i - 1])) {
                saidx_t b = L[i];
                if (b < u) b = u - 1;
                for (saidx_t t = L[i - 1]; t > b; t--) {
                    A[t] += A[t + 1];
                    A[t + 1] = 0;
                    uint64_t choices = (((uint64_t)(A[t] + 1) * (uint64_t)(A[t]))) >> 1;
                    S[t] += choices;
                }
                if (b >= u) A[b] += A[b + 1];
                A[b + 1] = 0;
            }
            if (L[i] >= u) A[L[i]]++;
        }
        Pmax = 0.0L;
        for (long int i = u; i <= v; i++) {
            uint64_t choices = (((uint64_t)n - (uint64_t)i) * ((uint64_t)n - (uint64_t)i + 1U)) >> 1;
            long double curP = ((long double)S[i]) / (long double)choices;
            long double curPMax = powl(curP, 1.0L / ((long double)i));
            if (Pmax < curPMax) Pmax = curPMax;
        }
        long double pu = Pmax + ZALPHA_L * sqrtl(Pmax * (1.0L - Pmax) / ((long double)(n - 1)));
        if (pu > 1.0L) pu = 1.0L;
        lrs_res = (double)(-log2l(pu));
    }
}

#define main v5_bench_dummy_main
#include "/work/v5_suite.cpp"
#undef main

int main() {
    const size_t lens[3] = {1000000, 2025216, 4000000};
    for (int idx = 0; idx < 3; ++idx) {
        size_t L = lens[idx];
        std::vector<uint8_t> bits;
        gen_bits_stream(42, L, bits);

        double h_sa_tt = 0.0, h_sa_lrs = 0.0, h_tt_only = 0.0, dummy_lrs = 0.0;
        nist_SAalgs32(bits.data(), (long)L, h_sa_tt, h_sa_lrs, true);
        nist_SAalgs32(bits.data(), (long)L, h_tt_only, dummy_lrs, false);
        PbTupleRes pb = run_pb_ttuple(bits.data(), (long)L, 2);

        double t_sa_ms = 0.0, t_ttonly_ms = 0.0, t_pb_ms = 0.0;
        const int R = 5;
        for (int r = 0; r < R; ++r) {
            auto t0 = std::chrono::high_resolution_clock::now();
            nist_SAalgs32(bits.data(), (long)L, h_sa_tt, h_sa_lrs, true);
            auto t1 = std::chrono::high_resolution_clock::now();
            nist_SAalgs32(bits.data(), (long)L, h_tt_only, dummy_lrs, false);
            auto t2 = std::chrono::high_resolution_clock::now();
            pb = run_pb_ttuple(bits.data(), (long)L, 2);
            auto t3 = std::chrono::high_resolution_clock::now();
            t_sa_ms     += std::chrono::duration<double, std::milli>(t1 - t0).count();
            t_ttonly_ms += std::chrono::duration<double, std::milli>(t2 - t1).count();
            t_pb_ms     += std::chrono::duration<double, std::milli>(t3 - t2).count();
        }
        std::printf("L=%zu | SAalgs32(tTuple+LRS): %.2f ms (tt=%.6f, lrs=%.6f) | NIST tTuple-only: %.2f ms (tt=%.6f) | PB-tTuple: %.2f ms (pb=%.6f, t=%d)\n",
                    L, t_sa_ms / R, h_sa_tt, h_sa_lrs, t_ttonly_ms / R, h_tt_only, t_pb_ms / R, pb.h_est, pb.t_stop);
    }
    return 0;
}
EOF

g++ -O3 -std=c++17 /tmp/bench_ttuple_apple.cpp -o /tmp/bench_ttuple_apple -ldivsufsort -lcrypto
/tmp/bench_ttuple_apple | tee "$OUT/v6_ttuple_bench.txt"

echo "[3/4] Computing full 500-stream PB-tTuple calibration values on deterministic mc500 (s=0..499)..."
echo "tag,L,h_pb_bit,t_pb_bit" > "$OUT/v6_mc500_pb.csv"
{
    /tmp/v6_supp pb_batch_bits 0 124 2025216 mc500 > /tmp/pb_p1.csv &
    /tmp/v6_supp pb_batch_bits 125 249 2025216 mc500 > /tmp/pb_p2.csv &
    /tmp/v6_supp pb_batch_bits 250 374 2025216 mc500 > /tmp/pb_p3.csv &
    /tmp/v6_supp pb_batch_bits 375 499 2025216 mc500 > /tmp/pb_p4.csv &
    wait
}
cat /tmp/pb_p1.csv /tmp/pb_p2.csv /tmp/pb_p3.csv /tmp/pb_p4.csv >> "$OUT/v6_mc500_pb.csv"
rm -f /tmp/pb_p*.csv

echo "[4/4] Running $(wc -l < /work/jobs_v6.txt) V6 jobs across 16 parallel workers..."
run_v6_job() {
    local line="$1"
    IFS='|' read -r tag gencmd w k meff do_ni do_ev <<< "$line"
    local tmpf="/tmp/v6job_${tag}.bin"
    # shellcheck disable=SC2086
    /tmp/v6_supp $gencmd "$tmpf"
    if [ "$do_ni" = "1" ]; then
        "$EA_NI" -v -o "$OUT/v6_json_ni/${tag}.json" "$tmpf" "$w" > /dev/null 2>&1 || true
    fi
    if [ "$do_ev" = "1" ]; then
        /tmp/v6_supp eval "$tag" "$tmpf" "$w" "$k" "$meff" > "$OUT/v6_eval_parts/${tag}.csv"
    fi
    rm -f "$tmpf"
}
export -f run_v6_job
export EA_NI OUT

grep -v '^$' /work/jobs_v6.txt | xargs -P 16 -I {} bash -c 'run_v6_job "$@"' _ "{}"

echo "tag,L,w,k_decl,k_obs,m_eff,xbar,sigma,h_std_bs,h_camc_sym,h_pb_sym,t_pb_sym,h_pb_bit,t_pb_bit" > "$OUT/all_v6_eval.csv"
cat "$OUT"/v6_eval_parts/*.csv >> "$OUT/all_v6_eval.csv"
rm -rf "$OUT/v6_eval_parts"

echo "ALL V6 DOCKER JOBS FINISHED CLEANLY!"
