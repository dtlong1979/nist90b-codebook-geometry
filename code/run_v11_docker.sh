#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1

EA_NI="/SP800-90B_EntropyAssessment/cpp/ea_non_iid"
EA_IID="/SP800-90B_EntropyAssessment/cpp/ea_iid"
OUT="/v11_work/out"
mkdir -p "$OUT/json_ni" "$OUT/logs_iid" "$OUT/eval_parts" "$OUT/hw_prep"

echo "[1/4] Compiling v5_suite, v6_supp, and v11_killshots..."
g++ -O3 -std=c++17 /v5_work/v5_suite.cpp -o /tmp/v5_suite -lcrypto
sed 's|#include "/work/v5_suite.cpp"|#include "/v5_work/v5_suite.cpp"|g' /v5_work/v6_supp.cpp > /tmp/v6_supp_patched.cpp
g++ -O3 -std=c++17 /tmp/v6_supp_patched.cpp -o /tmp/v6_supp -lcrypto
g++ -O3 -std=c++17 /v11_work/v11_killshots.cpp -o /tmp/v11_killshots -ldivsufsort -lcrypto

echo "[2/4] Running brute-force LCP interval self-test..."
/tmp/v11_killshots selftest

echo "[3/4] Preparing & evaluating Real Hardware TRNG Datasets + 100 OS-RNG streams..."
for widx in 0 1 2 3 4; do
    boff=$((widx * 2025216))
    /tmp/v11_killshots prep_fpga_bits /v11_work/hw_datasets/golden_reference.bin "$boff" 2025216 "$OUT/hw_prep/fpga_gold_w${widx}.bin"
    /tmp/v11_killshots prep_fpga_bits /v11_work/hw_datasets/data_under_attack.bin "$boff" 2025216 "$OUT/hw_prep/fpga_atk_w${widx}.bin"
done

/tmp/v11_killshots prep_fpga_k10 /v11_work/hw_datasets/golden_reference.bin nat 1000000 "$OUT/hw_prep/fpga_k10_nat.bin"
/tmp/v11_killshots prep_fpga_k10 /v11_work/hw_datasets/golden_reference.bin xs3 1000000 "$OUT/hw_prep/fpga_k10_xs3.bin"
/tmp/v11_killshots prep_fpga_k10 /v11_work/hw_datasets/golden_reference.bin opt 1000000 "$OUT/hw_prep/fpga_k10_opt.bin"

run_hw_file() {
    local tag="$1"
    local fpath="$2"
    local w="$3"
    local k="$4"
    local meff="$5"
    local do_ni="$6"
    if [ "$do_ni" = "1" ] && [ ! -s "$OUT/json_ni/${tag}.json" ]; then
        "$EA_NI" -i -a -v -o "$OUT/json_ni/${tag}.json" "$fpath" "$w" > "$OUT/json_ni/${tag}.log" 2>&1 || true
    fi
    /tmp/v11_killshots eval11 "$tag" "$fpath" "$w" "$k" "$meff" > "$OUT/eval_parts/hw_${tag}.csv"
}
export -f run_hw_file
export EA_NI OUT

{
    for widx in 0 1 2 3 4; do
        echo "fpga_gold_w${widx} $OUT/hw_prep/fpga_gold_w${widx}.bin 1 2 64.000000 1"
        echo "fpga_atk_w${widx} $OUT/hw_prep/fpga_atk_w${widx}.bin 1 2 64.000000 1"
    done
    echo "fpga_k10_nat $OUT/hw_prep/fpga_k10_nat.bin 4 10 42.947293 1"
    echo "fpga_k10_xs3 $OUT/hw_prep/fpga_k10_xs3.bin 4 10 54.916109 1"
    echo "fpga_k10_opt $OUT/hw_prep/fpga_k10_opt.bin 4 10 59.241956 1"
    echo "nist_ringosc /v11_work/hw_datasets/nist_ringOsc-nist.bin 1 2 64.000000 1"
    echo "nist_truerand1 /v11_work/hw_datasets/nist_truerand_1bit.bin 1 2 64.000000 1"
    echo "nist_truerand4 /v11_work/hw_datasets/nist_truerand_4bit.bin 4 16 64.000000 1"
    echo "nist_truerand8 /v11_work/hw_datasets/nist_truerand_8bit.bin 8 256 64.000000 1"
    echo "nist_normal8 /v11_work/hw_datasets/nist_normal.bin 8 256 64.000000 1"
    echo "xsmb_true_nat /v5_work/inputs/xsmb_true_nat.bin 4 10 42.947293 0"
    echo "xsmb_true_xs3 /v5_work/inputs/xsmb_true_xs3.bin 4 10 54.916109 0"
    echo "xsmb_true_opt /v5_work/inputs/xsmb_true_opt.bin 4 10 59.241956 0"
} | xargs -P 12 -n 6 bash -c 'run_hw_file "$1" "$2" "$3" "$4" "$5" "$6"' _

run_osrng_one() {
    local idx="$1"
    local tag
    tag=$(printf "osrng_packed_s%03d" "$idx")
    local tf="/tmp/${tag}.bin"
    /tmp/v11_killshots unpack_osrng /v5_work/out/osrng100_packed.bin "$idx" "$tf"
    /tmp/v11_killshots eval11 "$tag" "$tf" 1 2 64.000000 > "$OUT/eval_parts/${tag}.csv"
    rm -f "$tf"
}
export -f run_osrng_one

seq 0 99 | xargs -P 16 -n 1 bash -c 'run_osrng_one "$1"' _

echo "[4/4] Running synthetic & SOTA baseline jobs across 16 parallel workers..."
run_job11() {
    local line="$1"
    IFS='|' read -r tag prog gencmd w k meff do_ni <<< "$line"
    local tmpf="/tmp/j11_${tag}.bin"
    if [ "$prog" = "v5" ]; then
        # shellcheck disable=SC2086
        /tmp/v5_suite $gencmd "$tmpf"
    elif [ "$prog" = "v6" ]; then
        # shellcheck disable=SC2086
        /tmp/v6_supp $gencmd "$tmpf"
    else
        # shellcheck disable=SC2086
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

tr -d '\r' < /v11_work/jobs_v11.txt | grep -v '^$' | xargs -P 16 -I {} bash -c 'run_job11 "$@"' _ "{}"

echo "tag,L,w,k_decl,k_obs,h_std_bs,h_camc_sym,h_kim_bs,woo_sym_a2,woo_sym_a6,woo_bit_a2,woo_bit_a6,pb_sym,t_pb_sym,pb_bit,t_pb_bit,pbc_sym,t_pbc_sym,pbc_bit,t_pbc_bit" > "$OUT/all_v11_eval.csv"
cat "$OUT"/eval_parts/*.csv >> "$OUT/all_v11_eval.csv"
rm -rf "$OUT/eval_parts" "$OUT/hw_prep"

echo "ALL V11 KILL-SHOT DOCKER JOBS COMPLETED CLEANLY!"
