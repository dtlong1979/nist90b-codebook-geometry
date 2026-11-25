# -*- coding: utf-8 -*-
"""Generate job tables and bash runner for V5 Docker execution."""
import json
import math
import os

WORK = os.environ.get('NIST90B_WORK', '.')
with open(os.path.join(WORK, 'v5_theory.json'), 'r', encoding='utf-8') as f:
    TH = json.load(f)

ks_30 = [3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 16, 17, 24, 31, 32,
         33, 37, 48, 63, 64, 65, 96, 127, 128, 129, 160, 192, 240, 255, 256]
L_12 = [500000, 700000, 900000, 1000000, 1200000, 1500000,
        1800000, 2025216, 2500000, 3000000, 3600000, 4000000]

jobs = []  # Each line: tag | gen_cmd | w | k_decl | m_eff | run_non_iid(0/1) | run_iid(0/1) | run_eval(0/1)

# 1. 30 alphabets x 10 seeds at L = 1,000,000
for k in ks_30:
    info = TH['natural_k'][str(k)]
    w = info['w']
    meff = info['m_eff']
    for s in range(10):
        # s=0 for k<=64 (19 of them) was already run in V3, but running all 10 uniformly with eval guarantees clean paired CSV+JSON!
        tag = f"ksweep_k{k}_s{s}"
        jobs.append(f"{tag}|mod {k} {s} 1000000|{w}|{k}|{meff:.6f}|1|0|1")

# 2. 6 codebooks at (k=10, w=4, L=1,000,000) x 20 seeds (+ ea_iid on s=0..2)
for cb in ['nat', 'gray', 'aiken', 'xs3', 'opt', 'min']:
    meff = TH['codebooks_k10_w4'][cb]['m_eff']
    for s in range(20):
        run_iid = 1 if (cb in ['nat', 'xs3', 'opt'] and s < 3) else 0
        tag = f"cb10_{cb}_s{s}"
        jobs.append(f"{tag}|codebook {cb} {s} 1000000|4|10|{meff:.6f}|1|{run_iid}|1")

# 2b. CAMC conservatism & stuck-bit fault tests at (k=10, w=4, L=1,000,000) x 10 seeds
meff_nat10 = TH['codebooks_k10_w4']['nat']['m_eff']
for tag_p, dtype, prm in [
    ('sym_spike20', 'sym_spike', '0.20'),
    ('sym_spike30', 'sym_spike', '0.30'),
    ('sym_markov25', 'sym_markov', '0.25'),
    ('stuck_b0', 'stuck_b0', '0.0'),
]:
    for s in range(10):
        tag = f"camcdef_{tag_p}_s{s}"
        jobs.append(f"{tag}|sym_defect {dtype} {prm} {s} 1000000|4|10|{meff_nat10:.6f}|1|0|1")

# 3. Length sweep: 12 lengths x 20 seeds (run_non_iid=0 for s=0..4 since already in json_lsweep, 1 for s=5..19; run_eval=1 for all 0..19!)
for Lv in L_12:
    for s in range(20):
        run_ni = 0 if s < 5 else 1
        tag = f"lsweep_L{Lv}_s{s}"
        jobs.append(f"{tag}|bits {2000 + s} {Lv}|1|2|64.000000|{run_ni}|0|1")

# 4. Reference ensemble at L = 2,025,216: SHA-256 CTR s=0..499 (run_non_iid=0 for 0..99, 1 for 100..499; run_eval=1 for 0..99)
for s in range(500):
    run_ni = 0 if s < 100 else 1
    run_ev = 1 if s < 100 else 0  # 100 evals give tight reference stats for PB-tTuple
    tag = f"mc500_s{s}"
    jobs.append(f"{tag}|bits {s} 2025216|1|2|64.000000|{run_ni}|0|{run_ev}")

# 4b. OS-RNG validation ensemble s=50..99 (50 new streams -> M_OS=100 total)
for s in range(50, 100):
    tag = f"osrng_s{s}"
    jobs.append(f"{tag}|osrng 2025216|1|2|64.000000|1|0|1")

# 4c. 13 binary defect models x 30 seeds at L = 2,025,216 (s=0..9 of first 11 already have ea_non_iid in v4_addendum!)
def_specs = [
    ('bern_505', 'bernoulli', '0.505', True),
    ('bern_510', 'bernoulli', '0.510', True),
    ('bern_520', 'bernoulli', '0.520', True),
    ('bern_550', 'bernoulli', '0.550', True),
    ('markov_510', 'markov', '0.510', True),
    ('markov_520', 'markov', '0.520', True),
    ('markov_550', 'markov', '0.550', True),
    ('drift_020', 'drift', '0.020', True),
    ('drift_050', 'drift', '0.050', True),
    ('slot3_530', 'slot3', '0.530', True),
    ('slot3_560', 'slot3', '0.560', True),
    ('zslot3_030', 'zslot3', '0.030', False),
    ('zslot3_060', 'zslot3', '0.060', False),
]
for dtag, dmode, dprm, existed_0_9 in def_specs:
    for s in range(30):
        run_ni = 0 if (existed_0_9 and s < 10) else 1
        seed_val = 5000 + s
        tag = f"def_{dtag}_s{s}"
        jobs.append(f"{tag}|bin_defect {dmode} {dprm} {seed_val} 2025216|1|2|64.000000|{run_ni}|0|1")

# 5. XSMB Case Study reference streams (M=30 for full L=843588 and each distinct cage length)
for name_len, Lc in [('ref_full843k', 843588), ('ref_cage212k', 212868), ('ref_cage181k', 181332), ('ref_cage157k', 157680), ('ref_cage78k', 78840)]:
    for s in range(30):
        run_iid = 1 if s == 0 else 0
        tag = f"xsmb_{name_len}_s{s}"
        jobs.append(f"{tag}|mod 10 {9000 + s} {Lc}|4|10|{meff_nat10:.6f}|1|{run_iid}|1")

jobs_path = os.path.join(WORK, 'jobs_v5.txt')
with open(jobs_path, 'w', encoding='utf-8', newline='\n') as f:
    for j in jobs:
        f.write(j + '\n')

ni_cnt = sum(int(j.split('|')[5]) for j in jobs)
iid_cnt = sum(int(j.split('|')[6]) for j in jobs)
ev_cnt = sum(int(j.split('|')[7]) for j in jobs)
print(f"Total jobs={len(jobs)}: new ea_non_iid={ni_cnt}, ea_iid={iid_cnt}, v5_eval={ev_cnt}")

sh_script = f"""#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1

EA_NI="/SP800-90B_EntropyAssessment/cpp/ea_non_iid"
EA_IID="/SP800-90B_EntropyAssessment/cpp/ea_iid"
OUT="/work/out"
mkdir -p "$OUT/json_ni" "$OUT/logs_iid" "$OUT/eval_parts" "$OUT/xsmb"

echo "[1/3] Compiling v5_suite.cpp against NIST SP 800-90B headers..."
g++ -O3 -std=c++17 -I/SP800-90B_EntropyAssessment/cpp /work/v5_suite.cpp -o /tmp/v5_suite -lcrypto -lbz2 -ldivsufsort -ldivsufsort64 -ljsoncpp -lmpfr -lgmp

echo "[2/3] Running XSMB empirical binary files (true-order, 3 codebooks, 5 de-multiplexed cages, pre/post-2017)..."
run_emp() {{
    local name="$1"
    local fpath="$2"
    local w="$3"
    local k="$4"
    local meff="$5"
    "$EA_NI" -v -o "$OUT/xsmb/${{name}}_ni.json" "$fpath" "$w" > "$OUT/xsmb/${{name}}_ni.log" 2>&1 || true
    OMP_NUM_THREADS=4 "$EA_IID" -v "$fpath" "$w" > "$OUT/xsmb/${{name}}_iid.log" 2>&1 || true
    /tmp/v5_suite eval "$name" "$fpath" "$w" "$k" "$meff" > "$OUT/eval_parts/emp_${{name}}.csv"
}}
export -f run_emp
export EA_NI EA_IID OUT

{{
    echo "xsmb_true_nat /work/inputs/xsmb_true_nat.bin 4 10 {TH['codebooks_k10_w4']['nat']['m_eff']:.6f}"
    echo "xsmb_true_xs3 /work/inputs/xsmb_true_xs3.bin 4 10 {TH['codebooks_k10_w4']['xs3']['m_eff']:.6f}"
    echo "xsmb_true_opt /work/inputs/xsmb_true_opt.bin 4 10 {TH['codebooks_k10_w4']['opt']['m_eff']:.6f}"
    echo "xsmb_cage0 /work/inputs/xsmb_cage0.bin 4 10 {meff_nat10:.6f}"
    echo "xsmb_cage1 /work/inputs/xsmb_cage1.bin 4 10 {meff_nat10:.6f}"
    echo "xsmb_cage2 /work/inputs/xsmb_cage2.bin 4 10 {meff_nat10:.6f}"
    echo "xsmb_cage3 /work/inputs/xsmb_cage3.bin 4 10 {meff_nat10:.6f}"
    echo "xsmb_cage4 /work/inputs/xsmb_cage4.bin 4 10 {meff_nat10:.6f}"
    echo "xsmb_pre2017_nat /work/inputs/xsmb_pre2017_nat.bin 4 10 {meff_nat10:.6f}"
    echo "xsmb_post2017_nat /work/inputs/xsmb_post2017_nat.bin 4 10 {meff_nat10:.6f}"
}} | xargs -P 5 -n 5 bash -c 'run_emp "$1" "$2" "$3" "$4" "$5"' _

echo "[3/3] Running {len(jobs)} synthetic & calibration jobs across 16 parallel workers..."
run_job() {{
    local line="$1"
    IFS='|' read -r tag gencmd w k meff do_ni do_iid do_ev <<< "$line"
    local tmpf="/tmp/job_${{tag}}.bin"
    # shellcheck disable=SC2086
    /tmp/v5_suite gen $gencmd "$tmpf"
    if [ "$do_ni" = "1" ]; then
        "$EA_NI" -v -o "$OUT/json_ni/${{tag}}.json" "$tmpf" "$w" > /dev/null 2>&1 || true
    fi
    if [ "$do_iid" = "1" ]; then
        "$EA_IID" -v "$tmpf" "$w" > "$OUT/logs_iid/${{tag}}.log" 2>&1 || true
    fi
    if [ "$do_ev" = "1" ]; then
        /tmp/v5_suite eval "$tag" "$tmpf" "$w" "$k" "$meff" > "$OUT/eval_parts/${{tag}}.csv"
    fi
    rm -f "$tmpf"
}}
export -f run_job

grep -v '^$' /work/jobs_v5.txt | xargs -P 16 -I {{}} bash -c 'run_job "$@"' _ "{{}}"

echo "tag,L,w,k_decl,k_obs,m_eff,xbar,sigma,h_std_bs,h_camc_sym,h_pb_sym,t_pb_sym,h_pb_bit,t_pb_bit" > "$OUT/all_v5_eval.csv"
cat "$OUT"/eval_parts/*.csv >> "$OUT/all_v5_eval.csv"
rm -rf "$OUT/eval_parts"

echo "ALL V5 DOCKER JOBS FINISHED CLEANLY!"
"""

sh_path = os.path.join(WORK, 'run_v5_docker.sh')
with open(sh_path, 'w', encoding='utf-8', newline='\n') as f:
    f.write(sh_script)
print("Saved", sh_path)
