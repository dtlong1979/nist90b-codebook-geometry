# -*- coding: utf-8 -*-
"""Generate jobs_v11.txt for V11 Kill-Shot Experiments (K1, K2, K3) from repository root."""
import json
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
theory = json.loads((REPO / 'certificates' / 'v5_theory.json').read_text(encoding='utf-8'))
nat_k = theory['natural_k']

# Format per job line:
# tag | gen_prog | gen_args | w | k_decl | meff | do_ea_ni
jobs = []

# 1. All 30 alphabets from V5 (exact tags `ksweep_k{k}_s{s}` matching json_ni, M=10 seeds 0..9, L=10^6)
KS_30 = [3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 16, 17, 24, 31, 32,
         33, 37, 48, 63, 64, 65, 96, 127, 128, 129, 160, 192, 240, 255, 256]
for k in KS_30:
    info = nat_k[str(k)]
    w = info['w']
    meff = info['m_eff']
    for s in range(10):
        jobs.append(f"ksweep_k{k}_s{s}|v5|gen mod {k} {s} 1000000|{w}|{k}|{meff:.6f}|0")

# 2. Six 4-bit codebooks at k=10, L=10^6 (exact tags `cb10_{cb}_s{s}`, M=20) + CAMC scope/FIFO replay suite
for cb in ('min', 'nat', 'aiken', 'gray', 'xs3', 'opt'):
    meff = theory['codebooks_k10_w4'][cb]['m_eff']
    for s in range(20):
        jobs.append(f"cb10_{cb}_s{s}|v5|gen codebook {cb} {s} 1000000|4|10|{meff:.6f}|0")

meff_nat10 = theory['codebooks_k10_w4']['nat']['m_eff']
meff_xs310 = theory['codebooks_k10_w4']['xs3']['m_eff']

for s in range(20):
    jobs.append(f"camc6_iid37_nat_s{s:02d}|v6|gen6 sym_iid_c37 nat {s} 1000000|4|10|{meff_nat10:.6f}|0")
for s in range(10):
    jobs.append(f"camcdef_sym_markov25_s{s}|v5|gen sym_defect sym_markov 0.25 {s} 1000000|4|10|{meff_nat10:.6f}|0")
    jobs.append(f"camcdef_stuck_b0_s{s}|v5|gen sym_defect stuck_b0 0.0 {s} 1000000|4|10|{meff_nat10:.6f}|0")
    jobs.append(f"camc6_fifo_j6_nat_s{s:02d}|v6|gen6 sym_fifo_j6 nat {s} 1000000|4|10|{meff_nat10:.6f}|0")
    jobs.append(f"camc6_fifo_j6_xs3_s{s:02d}|v6|gen6 sym_fifo_j6 xs3 {s} 1000000|4|10|{meff_xs310:.6f}|0")

# 3. K1 NEW Non-6-bit-aligned variable-lag FIFO buffer replay (blk_sz=1 [4-bit] and blk_sz=2 [8-bit], N=10, WITH ea_non_iid!)
for blk_sz in (1, 2):
    for cb, meff in (('nat', meff_nat10), ('xs3', meff_xs310)):
        for s in range(10):
            jobs.append(f"fifo_b{blk_sz}_{cb}_s{s:02d}|v11|gen_fifo {blk_sz} {cb} {s} 1000000|4|10|{meff:.6f}|1")

# 4. ALL 500 Holdout streams (seeds 1000..1499, exact tags `holdout_s{s:04d}`) + 100 Calibration sample (seeds 0..99, `mc500_s{s}`)
for s in range(1000, 1500):
    jobs.append(f"holdout_s{s:04d}|v5|gen bits {s} 2025216|1|2|64.000000|0")
for s in range(100):
    jobs.append(f"mc500_s{s}|v5|gen bits {s} 2025216|1|2|64.000000|0")

# 4b. Length sweep (12 lengths x 20 seeds, exact tags `lsweep_L{Lv}_s{s}` with seed `2000 + s` for Fig 2!)
L_12 = [500000, 700000, 900000, 1000000, 1200000, 1500000,
        1800000, 2025216, 2500000, 3000000, 3600000, 4000000]
for Lv in L_12:
    for s in range(20):
        jobs.append(f"lsweep_L{Lv}_s{s}|v5|gen bits {2000 + s} {Lv}|1|2|64.000000|0")

# 5. Defective & Stationary Periodic Blind-Spot Suite (exact tags & seeds matching V5/V7/V8 ea_non_iid JSON logs!)
for dtag, dmode, dprm in [
    ('bern_505', 'bernoulli', '0.505'),
    ('bern_520', 'bernoulli', '0.520'),
    ('markov_520', 'markov', '0.520'),
    ('drift_020', 'drift', '0.020'),
    ('drift_050', 'drift', '0.050'),
    ('zslot3_030', 'zslot3', '0.030'),
    ('zslot3_060', 'zslot3', '0.060'),
]:
    for s in range(30):
        jobs.append(f"def_{dtag}_s{s}|v5|gen bin_defect {dmode} {dprm} {5000 + s} 2025216|1|2|64.000000|0")

for mode in ('stat_p5_1p15', 'stat_p5_2p10', 'stat_p5_2p15',
             'stat_p7_1p18', 'stat_p7_3p10', 'stat_p7_3p15', 'stat_p7_3c10'):
    for s in range(30):
        jobs.append(f"def7_{mode}_s{s:02d}|v6|gen6 {mode} {s} 2025216|1|2|64.000000|0")

for s in range(10):
    jobs.append(f"def6_pack_w3_p5_2p10_s{s:02d}|v6|gen6 pack_w3_p5_2p10 {s} 675072|3|8|64.000000|0")
    jobs.append(f"def7_pack_w5_p5_2p10_s{s:02d}|v6|gen6 pack_w5_p5_2p10 {s} 405043|5|32|64.000000|0")

for d_int in (3, 4, 5, 6, 7, 8, 30):
    d_str = f"0.{d_int:02d}"
    for s in range(30):
        jobs.append(f"def8_stat_p5_2p{d_int:02d}_s{s:02d}|v6|gen6 stat_p5_2p_d {d_str} {s} 2025216|1|2|64.000000|0")

for d_int in (4, 5):
    d_str = f"0.{d_int:02d}"
    for s in range(30):
        jobs.append(f"def8_L8M_stat_p5_2p{d_int:02d}_s{s:02d}|v6|gen6 stat_p5_2p_d {d_str} {s} 8100864|1|2|64.000000|0")

for s in range(30):
    jobs.append(f"def8_stat_p8_2c10_s{s:02d}|v6|gen6 stat_p8_2c10 {s} 2025216|1|2|64.000000|0")

jobs_path = REPO / 'data_and_eval' / 'jobs_v11.txt'
with open(jobs_path, 'w', encoding='utf-8', newline='\n') as f:
    f.write('\n'.join(jobs) + '\n')
print(f"Wrote {len(jobs)} jobs to {jobs_path}")
