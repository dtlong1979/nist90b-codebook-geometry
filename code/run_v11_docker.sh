#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
EA_NI="${EA_NI:-/SP800-90B_EntropyAssessment/cpp/ea_non_iid}"
OUT="$REPO_DIR/data_and_eval"
HW_DIR="$REPO_DIR/hw_datasets"
mkdir -p "$OUT/json_ni" "$OUT/eval_parts" "$OUT/hw_prep"

echo "[1/4] Compiling v5_suite, v6_supp, and v11_killshots from clean repository..."
g++ -O3 -std=c++17 "$REPO_DIR/code/v5_suite.cpp" -o /tmp/v5_suite -lcrypto
g++ -O3 -std=c++17 "$REPO_DIR/code/v6_supp.cpp" -o /tmp/v6_supp -lcrypto
g++ -O3 -std=c++17 "$REPO_DIR/code/v11_killshots.cpp" -o /tmp/v11_killshots -ldivsufsort -lcrypto

echo "[2/4] Running brute-force LCP interval self-test & generating job manifest..."
/tmp/v11_killshots selftest
python3 "$REPO_DIR/code/make_v11_jobs.py"

echo "[3/4] Evaluating archived 100 OS-RNG streams (+ hardware datasets if downloaded in hw_datasets/)..."
run_osrng_one() {
    local idx="$1"
    local tag
    tag=$(printf "osrng_packed_s%03d" "$idx")
    local tf="/tmp/${tag}.bin"
    /tmp/v11_killshots unpack_osrng "$OUT/osrng100_packed.bin" "$idx" "$tf"
    /tmp/v11_killshots eval11 "$tag" "$tf" 1 2 64.000000 > "$OUT/eval_parts/${tag}.csv"
    rm -f "$tf"
}
export -f run_osrng_one
export OUT
seq 0 99 | xargs -P 16 -n 1 bash -c 'run_osrng_one "$1"' _

if [ -s "$HW_DIR/golden_reference.bin" ] && [ -s "$HW_DIR/data_under_attack.bin" ]; then
    for widx in 0 1 2 3 4; do
        boff=$((widx * 2025216))
        /tmp/v11_killshots prep_fpga_bits "$HW_DIR/golden_reference.bin" "$boff" 2025216 "$OUT/hw_prep/fpga_gold_w${widx}.bin"
        /tmp/v11_killshots prep_fpga_bits "$HW_DIR/data_under_attack.bin" "$boff" 2025216 "$OUT/hw_prep/fpga_atk_w${widx}.bin"
        /tmp/v11_killshots eval11 "fpga_gold_w${widx}" "$OUT/hw_prep/fpga_gold_w${widx}.bin" 1 2 64.000000 > "$OUT/eval_parts/hw_fpga_gold_w${widx}.csv"
        /tmp/v11_killshots eval11 "fpga_atk_w${widx}" "$OUT/hw_prep/fpga_atk_w${widx}.bin" 1 2 64.000000 > "$OUT/eval_parts/hw_fpga_atk_w${widx}.csv"
    done
    /tmp/v11_killshots prep_fpga_k10 "$HW_DIR/golden_reference.bin" nat 1000000 "$OUT/hw_prep/fpga_k10_nat.bin"
    /tmp/v11_killshots prep_fpga_k10 "$HW_DIR/golden_reference.bin" xs3 1000000 "$OUT/hw_prep/fpga_k10_xs3.bin"
    /tmp/v11_killshots prep_fpga_k10 "$HW_DIR/golden_reference.bin" opt 1000000 "$OUT/hw_prep/fpga_k10_opt.bin"
    /tmp/v11_killshots eval11 "fpga_k10_nat" "$OUT/hw_prep/fpga_k10_nat.bin" 4 10 42.947293 > "$OUT/eval_parts/hw_fpga_k10_nat.csv"
    /tmp/v11_killshots eval11 "fpga_k10_xs3" "$OUT/hw_prep/fpga_k10_xs3.bin" 4 10 54.916109 > "$OUT/eval_parts/hw_fpga_k10_xs3.csv"
    /tmp/v11_killshots eval11 "fpga_k10_opt" "$OUT/hw_prep/fpga_k10_opt.bin" 4 10 59.241956 > "$OUT/eval_parts/hw_fpga_k10_opt.csv"
fi

echo "[4/4] Running synthetic & SOTA baseline jobs across 16 parallel workers..."
run_job11() {
    local line="$1"
    IFS='|' read -r tag prog gencmd w k meff do_ni <<< "$line"
    local tmpf="/tmp/j11_${tag}.bin"
    if [ "$prog" = "v5" ]; then
        /tmp/v5_suite $gencmd "$tmpf"
    elif [ "$prog" = "v6" ]; then
        /tmp/v6_supp $gencmd "$tmpf"
    else
        /tmp/v11_killshots $gencmd "$tmpf"
    fi
    if [ "$do_ni" = "1" ] && [ ! -s "$OUT/json_ni/${tag}.json" ]; then
        "$EA_NI" -i -a -v -o "$OUT/json_ni/${tag}.json" "$tmpf" "$w" > /dev/null 2>&1 || true
    fi
    /tmp/v11_killshots eval11 "$tag" "$tmpf" "$w" "$k" "$meff" > "$OUT/eval_parts/${tag}.csv"
    rm -f "$tmpf"
}
export -f run_job11
export EA_NI OUT

tr -d '\r' < "$OUT/jobs_v11.txt" | grep -v '^$' | xargs -P 16 -I {} bash -c 'run_job11 "$@"' _ "{}"
rm -rf "$OUT/eval_parts" "$OUT/hw_prep"
echo "ALL V11 BASE DOCKER JOBS COMPLETED CLEANLY!"
