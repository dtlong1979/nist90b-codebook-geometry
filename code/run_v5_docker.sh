#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1

EA_NI="/SP800-90B_EntropyAssessment/cpp/ea_non_iid"
EA_IID="/SP800-90B_EntropyAssessment/cpp/ea_iid"
OUT="/work/out"
mkdir -p "$OUT/json_ni" "$OUT/logs_iid" "$OUT/eval_parts" "$OUT/xsmb"

echo "[1/3] Compiling v5_suite.cpp..."
g++ -O3 -std=c++17 /work/v5_suite.cpp -o /tmp/v5_suite -lcrypto

echo "[2/3] Running XSMB empirical binary files (true-order, 3 codebooks, 5 de-multiplexed cages, pre/post-2017)..."
run_emp() {
    local name="$1"
    local fpath="$2"
    local w="$3"
    local k="$4"
    local meff="$5"
    "$EA_NI" -v -o "$OUT/xsmb/${name}_ni.json" "$fpath" "$w" > "$OUT/xsmb/${name}_ni.log" 2>&1 || true
    OMP_NUM_THREADS=4 "$EA_IID" -v "$fpath" "$w" > "$OUT/xsmb/${name}_iid.log" 2>&1 || true
    /tmp/v5_suite eval "$name" "$fpath" "$w" "$k" "$meff" > "$OUT/eval_parts/emp_${name}.csv"
}
export -f run_emp
export EA_NI EA_IID OUT

{
    echo "xsmb_true_nat /work/inputs/xsmb_true_nat.bin 4 10 42.947293"
    echo "xsmb_true_xs3 /work/inputs/xsmb_true_xs3.bin 4 10 54.916109"
    echo "xsmb_true_opt /work/inputs/xsmb_true_opt.bin 4 10 59.241956"
    echo "xsmb_cage0 /work/inputs/xsmb_cage0.bin 4 10 42.947293"
    echo "xsmb_cage1 /work/inputs/xsmb_cage1.bin 4 10 42.947293"
    echo "xsmb_cage2 /work/inputs/xsmb_cage2.bin 4 10 42.947293"
    echo "xsmb_cage3 /work/inputs/xsmb_cage3.bin 4 10 42.947293"
    echo "xsmb_cage4 /work/inputs/xsmb_cage4.bin 4 10 42.947293"
    echo "xsmb_pre2017_nat /work/inputs/xsmb_pre2017_nat.bin 4 10 42.947293"
    echo "xsmb_post2017_nat /work/inputs/xsmb_post2017_nat.bin 4 10 42.947293"
} | xargs -P 5 -n 5 bash -c 'run_emp "$1" "$2" "$3" "$4" "$5"' _

echo "[3/3] Running 1790 synthetic & calibration jobs across 16 parallel workers..."
run_job() {
    local line="$1"
    IFS='|' read -r tag gencmd w k meff do_ni do_iid do_ev <<< "$line"
    local tmpf="/tmp/job_${tag}.bin"
    # shellcheck disable=SC2086
    /tmp/v5_suite gen $gencmd "$tmpf"
    if [ "$do_ni" = "1" ]; then
        "$EA_NI" -v -o "$OUT/json_ni/${tag}.json" "$tmpf" "$w" > /dev/null 2>&1 || true
    fi
    if [ "$do_iid" = "1" ]; then
        "$EA_IID" -v "$tmpf" "$w" > "$OUT/logs_iid/${tag}.log" 2>&1 || true
    fi
    if [ "$do_ev" = "1" ]; then
        /tmp/v5_suite eval "$tag" "$tmpf" "$w" "$k" "$meff" > "$OUT/eval_parts/${tag}.csv"
    fi
    rm -f "$tmpf"
}
export -f run_job

grep -v '^$' /work/jobs_v5.txt | xargs -P 16 -I {} bash -c 'run_job "$@"' _ "{}"

echo "tag,L,w,k_decl,k_obs,m_eff,xbar,sigma,h_std_bs,h_camc_sym,h_pb_sym,t_pb_sym,h_pb_bit,t_pb_bit" > "$OUT/all_v5_eval.csv"
cat "$OUT"/eval_parts/*.csv >> "$OUT/all_v5_eval.csv"
rm -rf "$OUT/eval_parts"

echo "ALL V5 DOCKER JOBS FINISHED CLEANLY!"
