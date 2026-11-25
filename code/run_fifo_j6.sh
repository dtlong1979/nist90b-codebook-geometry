#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
EA_NI="/SP800-90B_EntropyAssessment/cpp/ea_non_iid"
OUT="/work/out"
mkdir -p "$OUT/v6_fifo_parts"

g++ -O3 -std=c++17 /work/v6_supp.cpp -o /tmp/v6_supp -lcrypto

run_one() {
    local cb="$1"
    local s="$2"
    local meff="$3"
    local tag="camc6_fifo_j6_${cb}_s$(printf '%02d' "$s")"
    local tmpf="/tmp/${tag}.bin"
    /tmp/v6_supp gen6 sym_fifo_j6 "$cb" "$s" 1000000 "$tmpf"
    "$EA_NI" -v -o "$OUT/v6_json_ni/${tag}.json" "$tmpf" 4 > /dev/null 2>&1 || true
    /tmp/v6_supp eval "$tag" "$tmpf" 4 10 "$meff" > "$OUT/v6_fifo_parts/${tag}.csv"
    rm -f "$tmpf"
}
export -f run_one
export EA_NI OUT

{
    for s in $(seq 0 9); do
        echo "nat $s 42.947293"
        echo "xs3 $s 54.916109"
    done
} | xargs -P 16 -n 3 bash -c 'run_one "$1" "$2" "$3"' _

cat "$OUT"/v6_fifo_parts/*.csv >> "$OUT/all_v6_eval.csv"
rm -rf "$OUT/v6_fifo_parts"
echo "FIFO_J6 DONE!"
