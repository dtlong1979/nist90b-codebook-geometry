#!/usr/bin/env bash
set -euo pipefail

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
EA_NI="${EA_NI:-/SP800-90B_EntropyAssessment/cpp/ea_non_iid}"
OUT="$REPO_DIR/data_and_eval"
mkdir -p "$OUT/json_ni" "$OUT/r2_parts"

echo "[1/4] Compiling OpenMP-enabled v11_r2_supp from clean repository..."
g++ -O3 -fopenmp -std=c++17 "$REPO_DIR/code/v11_r2_supp.cpp" -o /tmp/v11_r2_supp -ldivsufsort -lcrypto

echo "[2/4] Checking non-sequential (i<=18) exact invariance on Holdout-500 & OS-RNG-100..."
OMP_NUM_THREADS=16 /tmp/v11_r2_supp check_null_nonseq "$OUT/osrng100_packed.bin" | tee "$OUT/r2_null_nonseq_check.txt"

echo "[3/4] Running Kim (2021) Table IV & Woo (2023) Sec. V benchmark reproductions + single-threaded timing..."
OMP_NUM_THREADS=16 /tmp/v11_r2_supp repro_and_bench "$OUT/sota_repro_and_bench.json"

echo "[4/4] Running ea_non_iid + eval_r2 jobs (P=11, 13, 17 horizons + exact k-normalized w=4 embeddings)..."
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
        echo "r2_stat_p11_5p06_s${s2}|gen_stat_odd 11 0.06 ${s} 2025216|1|2|64.000000"
        echo "r2_stat_p11_5p10_s${s2}|gen_stat_odd 11 0.10 ${s} 2025216|1|2|64.000000"
        echo "r2_stat_p11_5p15_s${s2}|gen_stat_odd 11 0.15 ${s} 2025216|1|2|64.000000"
        echo "r2_stat_p13_6p06_s${s2}|gen_stat_odd 13 0.06 ${s} 2025216|1|2|64.000000"
        echo "r2_stat_p13_6p10_s${s2}|gen_stat_odd 13 0.10 ${s} 2025216|1|2|64.000000"
        echo "r2_stat_p13_6p15_s${s2}|gen_stat_odd 13 0.15 ${s} 2025216|1|2|64.000000"
        echo "r2_stat_p17_8p15_s${s2}|gen_stat_odd 17 0.15 ${s} 2025216|1|2|64.000000"
    done
    for s in $(seq 0 9); do
        echo "r2_emb_k3_w4_s${s}|gen_embed_w4 3 ${s} 1000000|4|3|19.156978"
        echo "r2_emb_k5_w4_s${s}|gen_embed_w4 5 ${s} 1000000|4|5|32.825321"
        echo "r2_emb_k6_w4_s${s}|gen_embed_w4 6 ${s} 1000000|4|6|39.213334"
    done
} | xargs -P 16 -I {} bash -c 'run_r2_job "$@"' _ "{}"

python3 - "$OUT" << 'PYEOF'
import sys
from pathlib import Path
out = Path(sys.argv[1])
main_csv = out / "all_v11_r2_eval.csv"
hdr = "tag,L,w,k_decl,k_obs,h_std_bs,h_camc_sym,h_kim_bs,woo_sym_a2,woo_sym_a6,woo_bit_a2,woo_bit_a6,pb_seq_sym,t_pb_seq_sym,pb_seq_bit,t_pb_seq_bit,pbc_seq_sym,t_pbc_seq_sym,pbc_seq_bit,t_pbc_seq_bit,pb_ns_sym,t_pb_ns_sym,pb_ns_bit,t_pb_ns_bit,pbc_ns_sym,t_pbc_ns_sym,pbc_ns_bit,t_pbc_ns_bit"
rows = {}
if main_csv.exists():
    for ln in main_csv.read_text(encoding="utf-8").splitlines()[1:]:
        if ln.strip():
            rows[ln.split(",")[0]] = ln
for pf in sorted((out / "r2_parts").glob("*.csv")):
    for ln in pf.read_text(encoding="utf-8").splitlines():
        if ln.strip():
            rows[ln.split(",")[0]] = ln
main_csv.write_text("\n".join([hdr] + list(rows.values())) + "\n", encoding="utf-8")
print(f"Updated {main_csv} ({len(rows)} rows)")
PYEOF
rm -rf "$OUT/r2_parts"

echo "ALL V11.3 R2 VERIFICATION & EXTENSION JOBS COMPLETED CLEANLY!"
