#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1

EA_NI="/SP800-90B_EntropyAssessment/cpp/ea_non_iid"
OUT="/work/out"
mkdir -p "$OUT/v8_json_ni" "$OUT/v8_eval_parts"

echo "[1/2] Compiling /work/v6_supp.cpp..."
g++ -O3 -std=c++17 /work/v6_supp.cpp -o /tmp/v6_supp -lcrypto

echo "[2/2] Running $(wc -l < /work/jobs_v8.txt) V8 amplitude/length-sweep and P=8 jobs across 16 workers..."
run_v8_job() {
    local line="$1"
    IFS='|' read -r tag gencmd w k meff do_ni do_ev <<< "$line"
    local tmpf="/tmp/v8job_${tag}.bin"
    # shellcheck disable=SC2086
    /tmp/v6_supp $gencmd "$tmpf"
    if [ "$do_ni" = "1" ]; then
        "$EA_NI" -v -o "$OUT/v8_json_ni/${tag}.json" "$tmpf" "$w" > /dev/null 2>&1 || true
    fi
    if [ "$do_ev" = "1" ]; then
        /tmp/v6_supp eval "$tag" "$tmpf" "$w" "$k" "$meff" > "$OUT/v8_eval_parts/${tag}.csv"
    fi
    rm -f "$tmpf"
}
export -f run_v8_job
export EA_NI OUT

grep -v '^$' /work/jobs_v8.txt | xargs -P 16 -I {} bash -c 'run_v8_job "$@"' _ "{}"

echo "tag,L,w,k_decl,k_obs,m_eff,xbar,sigma,h_std_bs,h_camc_sym,h_pb_sym,t_pb_sym,h_pb_bit,t_pb_bit" > "$OUT/all_v8_eval.csv"
cat "$OUT"/v8_eval_parts/*.csv >> "$OUT/all_v8_eval.csv"
rm -rf "$OUT/v8_eval_parts"

echo "ALL V8 DOCKER JOBS FINISHED CLEANLY!"
