#!/usr/bin/env bash
set -euo pipefail

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
OUT="$REPO_DIR/data_and_eval"
mkdir -p "$OUT/emb_parts"

echo "[1/3] Clean-clone compile check of code/v5_suite.cpp, code/v6_supp.cpp, code/v11_killshots.cpp, and code/v11_r2_supp.cpp..."
g++ -O3 -std=c++17 "$REPO_DIR/code/v5_suite.cpp" -o /tmp/v5_suite -lcrypto
g++ -O3 -std=c++17 "$REPO_DIR/code/v6_supp.cpp" -o /tmp/v6_supp -lcrypto
g++ -O3 -std=c++17 "$REPO_DIR/code/v11_killshots.cpp" -o /tmp/v11_killshots -ldivsufsort -lcrypto
g++ -O3 -fopenmp -std=c++17 "$REPO_DIR/code/v11_r2_supp.cpp" -o /tmp/v11_r2_supp -ldivsufsort -lcrypto
/tmp/v11_killshots selftest

echo "[2/3] Re-running 30 w=4 embedding rows with exact k_decl=k (3, 5, 6) and m_eff so raw CSV CAMC matches Table 1 directly..."
export OMP_NUM_THREADS=1
run_emb() {
    local line="$1"
    IFS='|' read -r tag k s meff <<< "$line"
    local tmpf="/tmp/emb_${tag}.bin"
    /tmp/v11_r2_supp gen_embed_w4 "$k" "$s" 1000000 "$tmpf"
    /tmp/v11_r2_supp eval_r2 "$tag" "$tmpf" 4 "$k" "$meff" > "$OUT/emb_parts/${tag}.csv"
    rm -f "$tmpf"
}
export -f run_emb
export OUT

{
    for s in $(seq 0 9); do
        echo "r2_emb_k3_w4_s${s}|3|${s}|19.156978"
        echo "r2_emb_k5_w4_s${s}|5|${s}|32.825321"
        echo "r2_emb_k6_w4_s${s}|6|${s}|39.213334"
    done
} | xargs -P 15 -I {} bash -c 'run_emb "$@"' _ "{}"

python3 - "$OUT" << 'PYEOF'
import sys
from pathlib import Path
out = Path(sys.argv[1])
main_csv = out / "all_v11_r2_eval.csv"
lines = main_csv.read_text(encoding="utf-8").splitlines()
hdr = lines[0]
rows = {ln.split(",")[0]: ln for ln in lines[1:] if ln.strip()}
for pf in sorted((out / "emb_parts").glob("*.csv")):
    for ln in pf.read_text(encoding="utf-8").splitlines():
        if ln.strip():
            rows[ln.split(",")[0]] = ln
main_csv.write_text("\n".join([hdr] + list(rows.values())) + "\n", encoding="utf-8")
print(f"Updated {main_csv} with exact k-normalized w=4 embedding rows ({len(rows)} total rows)")
PYEOF
rm -rf "$OUT/emb_parts"

echo "[3/3] Clean-clone verification completed!"
