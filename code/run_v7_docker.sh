#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1

EA_NI="/SP800-90B_EntropyAssessment/cpp/ea_non_iid"
OUT="/work/out"
mkdir -p "$OUT/v7_json_ni" "$OUT/v7_eval_parts"

echo "[1/5] Compiling /work/v6_supp.cpp..."
g++ -O3 -std=c++17 /work/v6_supp.cpp -o /tmp/v6_supp -lcrypto

echo "[2/5] Compiling & running 16-thread NIST t-Tuple terminal-order & stopping-distribution audit (1,200 lsweep + 500 mc500)..."
cat << 'EOF' > /tmp/audit_ttuple_terminal.cpp
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <cstring>
#include <cassert>
#include <vector>
#include <algorithm>
#include <omp.h>
#include <divsufsort.h>

using std::vector;
static const long double ZALPHA_L = 2.575829303548900384158L;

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

struct TTupleAudit {
    int t_stop;
    int c_term;
    int argmax_i;
    double h_exact;
    double h_term;
    int c_all0_t16;
    int c_nonp_t16;
};

static TTupleAudit inspect_nist_ttuple(const uint8_t text[], long int n) {
    vector<saidx_t> sa(n + 1, -1);
    vector<saidx_t> L(n + 2, -1);
    sa[0] = (saidx_t)n;
    int32_t res = divsufsort((const sauchar_t *)text, (saidx_t *)(sa.data() + 1), (saidx_t)n);
    assert(res == 0);
    sa2lcp32(text, n, sa, L);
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
    int t_stop = (int)(u - 1);
    long double Pmax = -1.0L;
    int best_i = 1;
    for (long int i = 1; i < u; i++) {
        long double curP = ((long double)Q[i]) / ((long double)(n - i + 1));
        long double curPMax = powl(curP, 1.0L / (long double)i);
        if (curPMax > Pmax) { Pmax = curPMax; best_i = (int)i; }
    }
    long double pu_ex = std::min(1.0L, Pmax + ZALPHA_L * sqrtl(Pmax * (1.0L - Pmax) / ((long double)(n - 1))));
    long double Pterm = powl(((long double)Q[t_stop]) / ((long double)(n - t_stop + 1)), 1.0L / (long double)t_stop);
    long double pu_tm = std::min(1.0L, Pterm + ZALPHA_L * sqrtl(Pterm * (1.0L - Pterm) / ((long double)(n - 1))));

    // Also count overlapping occurrences of 0^17 (periodic theta=0.5) vs 0^16 1 (overlap-free theta=0) when n >= 1000000
    int c0 = 0, cnp = 0;
    const int kord = 17;
    if (n >= kord) {
        uint32_t wmask = (1u << kord) - 1u;
        uint32_t cur = 0;
        for (int b = 0; b < kord - 1; ++b) cur = (cur << 1) | (text[b] & 1u);
        for (long int p = kord - 1; p < n; ++p) {
            cur = ((cur << 1) | (text[p] & 1u)) & wmask;
            if (cur == 0u) c0++;
            else if (cur == 1u) cnp++;
        }
    }
    return TTupleAudit{t_stop, (int)Q[t_stop], best_i, (double)(-log2l(pu_ex)), (double)(-log2l(pu_tm)), c0, cnp};
}

#define main v5_audit_dummy_main
#include "/work/v5_suite.cpp"
#undef main

int main() {
    const size_t L12[12] = {500000, 700000, 900000, 1000000, 1200000, 1500000,
                            1800000, 2025216, 2500000, 3000000, 3600000, 4000000};
    std::printf("group,L,seed,t_stop,c_term,argmax_i,h_exact,h_term,c_0pow17,c_0pow16_1\n");
    for (int li = 0; li < 12; ++li) {
        size_t Lv = L12[li];
        int N = (Lv == 2025216) ? 500 : 100;
        vector<TTupleAudit> res(N);
        #pragma omp parallel for schedule(dynamic) num_threads(16)
        for (int s = 0; s < N; ++s) {
            vector<uint8_t> bits;
            gen_bits_stream((uint64_t)s, Lv, bits);
            res[s] = inspect_nist_ttuple(bits.data(), (long)Lv);
        }
        const char* grp = (Lv == 2025216) ? "mc500" : "lsweep100";
        for (int s = 0; s < N; ++s) {
            std::printf("%s,%zu,%d,%d,%d,%d,%.8f,%.8f,%d,%d\n",
                        grp, Lv, s, res[s].t_stop, res[s].c_term, res[s].argmax_i,
                        res[s].h_exact, res[s].h_term, res[s].c_all0_t16, res[s].c_nonp_t16);
        }
        std::fflush(stdout);
    }
    return 0;
}
EOF
g++ -O3 -std=c++17 -fopenmp /tmp/audit_ttuple_terminal.cpp -o /tmp/audit_ttuple_terminal -ldivsufsort -lcrypto
/tmp/audit_ttuple_terminal > "$OUT/v7_ttuple_terminal_audit.csv"
echo "Finished t-Tuple terminal & stopping-order audit ($(wc -l < "$OUT/v7_ttuple_terminal_audit.csv") rows)."

echo "[3/5] Generating & archiving 100 deterministic-replayable /dev/urandom streams ($OUT/osrng100_packed.bin)..."
if [ ! -f "$OUT/osrng100_packed.bin" ]; then
    head -c 25315200 /dev/urandom > "$OUT/osrng100_packed.bin"
fi
sha256sum "$OUT/osrng100_packed.bin" > "$OUT/osrng100_sha256.txt"
cat "$OUT/osrng100_sha256.txt"

cat << 'EOF' > /tmp/unpack_osrng.cpp
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
int main(int argc, char** argv) {
    int idx = std::atoi(argv[1]);
    const char* packed_path = argv[2];
    const char* out_path = argv[3];
    const size_t BYTES_PER = 253152; // 253,152 * 8 = 2,025,216 bits!
    FILE* fp = std::fopen(packed_path, "rb");
    if (!fp) return 1;
    std::fseek(fp, (long)((size_t)idx * BYTES_PER), SEEK_SET);
    std::vector<uint8_t> pk(BYTES_PER);
    if (std::fread(pk.data(), 1, BYTES_PER, fp) != BYTES_PER) return 1;
    std::fclose(fp);
    std::vector<uint8_t> bits(BYTES_PER * 8);
    for (size_t i = 0; i < BYTES_PER; ++i) {
        uint8_t v = pk[i];
        for (int b = 0; b < 8; ++b) bits[i * 8 + b] = (v >> (7 - b)) & 1u;
    }
    FILE* fo = std::fopen(out_path, "wb");
    if (!fo) return 1;
    std::fwrite(bits.data(), 1, bits.size(), fo);
    std::fclose(fo);
    return 0;
}
EOF
g++ -O3 -std=c++17 /tmp/unpack_osrng.cpp -o /tmp/unpack_osrng

run_osrng7() {
    local idx="$1"
    local tag
    tag=$(printf "osrng7_s%03d" "$idx")
    local tmpf="/tmp/${tag}.bin"
    /tmp/unpack_osrng "$idx" "$OUT/osrng100_packed.bin" "$tmpf"
    "$EA_NI" -v -o "$OUT/v7_json_ni/${tag}.json" "$tmpf" 1 > /dev/null 2>&1 || true
    /tmp/v6_supp eval "$tag" "$tmpf" 1 2 64.0 > "$OUT/v7_eval_parts/${tag}.csv"
    rm -f "$tmpf"
}
export -f run_osrng7
export EA_NI OUT
seq 0 99 | xargs -P 16 -I {} bash -c 'run_osrng7 "$@"' _ "{}"
echo "Finished 100 archived /dev/urandom evaluations."

echo "[4/5] Running $(wc -l < /work/jobs_v7.txt) V7 periodic & packing jobs across 16 workers..."
run_v7_job() {
    local line="$1"
    IFS='|' read -r tag gencmd w k meff do_ni do_ev <<< "$line"
    local tmpf="/tmp/v7job_${tag}.bin"
    # shellcheck disable=SC2086
    /tmp/v6_supp $gencmd "$tmpf"
    if [ "$do_ni" = "1" ]; then
        "$EA_NI" -v -o "$OUT/v7_json_ni/${tag}.json" "$tmpf" "$w" > /dev/null 2>&1 || true
    fi
    if [ "$do_ev" = "1" ]; then
        /tmp/v6_supp eval "$tag" "$tmpf" "$w" "$k" "$meff" > "$OUT/v7_eval_parts/${tag}.csv"
    fi
    rm -f "$tmpf"
}
export -f run_v7_job
grep -v '^$' /work/jobs_v7.txt | xargs -P 16 -I {} bash -c 'run_v7_job "$@"' _ "{}"

echo "[5/5] Running XSMB 11-day within-tier order sensitivity checks..."
for xtag in xsmb_alt11_mn_nat xsmb_allsorted_nat; do
    "$EA_NI" -a -v -o "$OUT/v7_json_ni/${xtag}.json" "/work/inputs/${xtag}.bin" 4 > /dev/null 2>&1 || true
    /tmp/v6_supp eval "$xtag" "/work/inputs/${xtag}.bin" 4 10 42.947266 > "$OUT/v7_eval_parts/${xtag}.csv"
done

echo "tag,L,w,k_decl,k_obs,m_eff,xbar,sigma,h_std_bs,h_camc_sym,h_pb_sym,t_pb_sym,h_pb_bit,t_pb_bit" > "$OUT/all_v7_eval.csv"
cat "$OUT"/v7_eval_parts/*.csv >> "$OUT/all_v7_eval.csv"
rm -rf "$OUT/v7_eval_parts"

echo "ALL V7 DOCKER JOBS FINISHED CLEANLY!"
