#!/usr/bin/env bash
set -euo pipefail

EA_NI="/SP800-90B_EntropyAssessment/cpp/ea_non_iid"
OUT="/v11_work/out"
mkdir -p "$OUT/json_ni" "$OUT/r2_parts"

echo "[1/4] Compiling OpenMP-enabled v11_r2_supp..."
sed 's/^int main(/int v11_orig_main(/' /v11_work/v11_killshots.cpp > /tmp/v11_killshots_lib.cpp
g++ -O3 -fopenmp -std=c++17 /v11_work/v11_r2_supp.cpp -o /tmp/v11_r2_supp -ldivsufsort -lcrypto

echo "[2/4] Checking non-sequential (i<=18) exact invariance on Holdout-500 & OS-RNG-100 (16 threads)..."
OMP_NUM_THREADS=16 /tmp/v11_r2_supp check_null_nonseq | tee "$OUT/r2_null_nonseq_check.txt"

echo "[3/4] Running Kim (2021) Table IV & Woo (2023) Sec. V benchmark reproductions + single-threaded timing..."
OMP_NUM_THREADS=16 /tmp/v11_r2_supp repro_and_bench "$OUT/sota_repro_and_bench.json"

echo "[4/4] Running 150 new ea_non_iid + eval_r2 jobs (P=11, 13, 17 horizons + w=4 embeddings for k=3,5,6) across 16 workers..."
export OMP_NUM_THREADS=1
run_r2_job() {
    local line="$1"
    IFS='|' read -r tag gencmd w k meff <<< "$line"
    local tmpf="/tmp/r2_${tag}.bin"
    # shellcheck disable=SC2086
    /tmp/v11_r2_supp $gencmd "$tmpf"
    if [ ! -s "$OUT/json_ni/${tag}.json" ]; then
        "$EA_NI" -i -a -v -o "$OUT/json_ni/${tag}.json" "$tmpf" "$w" > /dev/null 2>&1 || true
    fi
    /tmp/v11_r2_supp eval_r2 "$tag" "$tmpf" "$w" "$k" "$meff" > "$OUT/r2_parts/${tag}.csv"
    rm -f "$tmpf"
}
export -f run_r2_job
export EA_NI OUT

{
    for s in $(seq 0 29); do
        s2=$(printf "%02d" "$s")
        echo "r2_stat_p11_5p10_s${s2}|gen_stat_odd 11 0.10 ${s} 2025216|1|2|64.000000"
        echo "r2_stat_p11_5p15_s${s2}|gen_stat_odd 11 0.15 ${s} 2025216|1|2|64.000000"
        echo "r2_stat_p13_6p15_s${s2}|gen_stat_odd 13 0.15 ${s} 2025216|1|2|64.000000"
        echo "r2_stat_p17_8p15_s${s2}|gen_stat_odd 17 0.15 ${s} 2025216|1|2|64.000000"
    done
    for s in $(seq 0 9); do
        echo "r2_emb_k3_w4_s${s}|gen_embed_w4 3 ${s} 1000000|4|16|17.441900"
        echo "r2_emb_k5_w4_s${s}|gen_embed_w4 5 ${s} 1000000|4|16|27.561500"
        echo "r2_emb_k6_w4_s${s}|gen_embed_w4 6 ${s} 1000000|4|16|34.093500"
    done
} | xargs -P 16 -I {} bash -c 'run_r2_job "$@"' _ "{}"

echo "tag,L,w,k_decl,k_obs,h_std_bs,h_camc_sym,h_kim_bs,woo_sym_a2,woo_sym_a6,woo_bit_a2,woo_bit_a6,pb_seq_sym,t_pb_seq_sym,pb_seq_bit,t_pb_seq_bit,pbc_seq_sym,t_pbc_seq_sym,pbc_seq_bit,t_pbc_seq_bit,pb_ns_sym,t_pb_ns_sym,pb_ns_bit,t_pb_ns_bit,pbc_ns_sym,t_pbc_ns_sym,pbc_ns_bit,t_pbc_ns_bit" > "$OUT/all_v11_r2_eval.csv"
cat "$OUT"/r2_parts/*.csv >> "$OUT/all_v11_r2_eval.csv"
rm -rf "$OUT/r2_parts"

echo "ALL V11.1 R2 VERIFICATION & EXTENSION JOBS COMPLETED CLEANLY!"
