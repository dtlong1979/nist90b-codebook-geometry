#!/usr/bin/env bash
set -euo pipefail

EA_NI="/SP800-90B_EntropyAssessment/cpp/ea_non_iid"
OUT="/v11_work/out"
mkdir -p "$OUT/json_ni" "$OUT/r2_p13_parts"

echo "=== COMPRESSION_TEST.H FINITE-SAMPLE G(z, d, N_B) ==="
sed -n '120,165p' /SP800-90B_EntropyAssessment/cpp/non_iid/compression_test.h || true
echo "=== NON_IID_MAIN.CPP CLI K=2 & H_SUBMITTER ==="
sed -n '425,460p' /SP800-90B_EntropyAssessment/cpp/non_iid_main.cpp || true

sed 's/^int main(/int v11_orig_main(/' /v11_work/v11_killshots.cpp > /tmp/v11_killshots_lib.cpp

cat > /tmp/v11_2_grid.cpp << 'EOF'
#include <omp.h>
#include "/tmp/v11_killshots_lib.cpp"

static double run_pb_custom_q(const uint8_t* s, long n, long Q_gate) {
    double p_u_max = -1.0;
    std::vector<uint32_t> cnt;
    for (int i = 1; i <= 18; ++i) {
        if (n / i < Q_gate) break;
        size_t tbl_sz = 1ULL << i;
        cnt.resize(tbl_sz);
        long best_q = 0, best_m = n / i;
        double best_ratio = -1.0;
        for (int phi = 0; phi < i; ++phi) {
            long m = (n - phi) / i;
            if (m < Q_gate) continue;
            long q_phi = 0;
            std::fill(cnt.begin(), cnt.end(), 0u);
            const uint8_t* ptr = s + phi;
            for (long b = 0; b < m; ++b) {
                uint32_t code = 0;
                for (int j = 0; j < i; ++j) code = (code << 1) | ptr[j];
                ptr += i;
                uint32_t c = ++cnt[code];
                if ((long)c > q_phi) q_phi = (long)c;
            }
            double ratio = (double)q_phi / (double)m;
            if (ratio > best_ratio) { best_ratio = ratio; best_q = q_phi; best_m = m; }
        }
        if (best_q >= Q_gate) {
            double p_hat = (double)best_q / (double)best_m;
            double pu = std::min(1.0, p_hat + ZALPHA * std::sqrt(p_hat * (1.0 - p_hat) / (double)best_m));
            double cur = std::pow(pu, 1.0 / (double)i);
            if (cur > p_u_max) p_u_max = cur;
        }
    }
    return (p_u_max >= 1.0) ? 0.0 : (-std::log2(p_u_max));
}

int main() {
    const long L = 2025216L;
    double c0s[4] = {0.25, 0.30, 0.32, 0.35};
    double gms[3] = {2.0, 2.5, 3.0};
    std::vector<long> qs;
    for (double c0 : c0s) for (double gm : gms) {
        long q = std::max(35L, (long)std::llround(c0 * std::pow(std::log((double)L), gm)));
        qs.push_back(q);
    }
    std::vector<double> sums(12, 0.0);
    std::vector<double> mins(12, 10.0);
    #pragma omp parallel
    {
        std::vector<double> lsums(12, 0.0);
        std::vector<double> lmins(12, 10.0);
        std::vector<uint8_t> bits;
        #pragma omp for schedule(dynamic)
        for (int s = 0; s < 500; ++s) {
            gen_bits_stream((uint64_t)s, L, bits);
            for (int g = 0; g < 12; ++g) {
                double v = run_pb_custom_q(bits.data(), L, qs[g]);
                lsums[g] += v;
                if (v < lmins[g]) lmins[g] = v;
            }
        }
        #pragma omp critical
        for (int g = 0; g < 12; ++g) {
            sums[g] += lsums[g];
            if (lmins[g] < mins[g]) mins[g] = lmins[g];
        }
    }
    int idx = 0;
    for (double c0 : c0s) for (double gm : gms) {
        std::printf("GRID c0=%.2f gm=%.1f Q=%ld mean_cal500=%.6f min_cal500=%.6f\n",
                    c0, gm, qs[idx], sums[idx] / 500.0, mins[idx]);
        ++idx;
    }
    return 0;
}
EOF
g++ -O3 -fopenmp -std=c++17 /tmp/v11_2_grid.cpp -o /tmp/v11_2_grid -ldivsufsort -lcrypto
OMP_NUM_THREADS=16 /tmp/v11_2_grid > "$OUT/cal500_grid_audit.txt"
cat "$OUT/cal500_grid_audit.txt"

g++ -O3 -fopenmp -std=c++17 /v11_work/v11_r2_supp.cpp -o /tmp/v11_r2_supp -ldivsufsort -lcrypto

export OMP_NUM_THREADS=1
run_r2_extra() {
    local line="$1"
    IFS='|' read -r tag gencmd w k meff <<< "$line"
    local tmpf="/tmp/r2_${tag}.bin"
    # shellcheck disable=SC2086
    /tmp/v11_r2_supp $gencmd "$tmpf"
    if [ ! -s "$OUT/json_ni/${tag}.json" ]; then
        "$EA_NI" -i -a -v -o "$OUT/json_ni/${tag}.json" "$tmpf" "$w" > /dev/null 2>&1 || true
    fi
    /tmp/v11_r2_supp eval_r2 "$tag" "$tmpf" "$w" "$k" "$meff" > "$OUT/r2_p13_parts/${tag}.csv"
    rm -f "$tmpf"
}
export -f run_r2_extra
export EA_NI OUT

{
    for s in $(seq 0 29); do
        s2=$(printf "%02d" "$s")
        echo "r2_stat_p11_5p06_s${s2}|gen_stat_odd 11 0.06 ${s} 2025216|1|2|64.000000"
        echo "r2_stat_p13_6p06_s${s2}|gen_stat_odd 13 0.06 ${s} 2025216|1|2|64.000000"
        echo "r2_stat_p13_6p10_s${s2}|gen_stat_odd 13 0.10 ${s} 2025216|1|2|64.000000"
    done
} | xargs -P 16 -I {} bash -c 'run_r2_extra "$@"' _ "{}"

cat "$OUT"/r2_p13_parts/*.csv > "$OUT/p11_p13_extra.csv"
rm -rf "$OUT/r2_p13_parts"
wc -l "$OUT/p11_p13_extra.csv"
echo "ALL V11.2 EXTRA DOCKER JOBS COMPLETED!"
