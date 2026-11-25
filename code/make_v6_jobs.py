# -*- coding: utf-8 -*-
import os

WORK = os.environ.get('NIST90B_WORK', '.')
jobs = []

# 1. Holdout null ensemble: M_holdout = 500 independent SHA-256 CTR streams (seeds 1000..1499) at L = 2,025,216 bits
for s in range(1000, 1500):
    jobs.append(f"holdout_s{s:04d}|gen bits {s} 2025216|1|2|64.0|1|1")

# 2. Paired OS-RNG ensemble: M_OS = 100 streams from /dev/urandom at L = 2,025,216 bits (both ea_non_iid AND PB-tTuple on identical file!)
for s in range(100):
    jobs.append(f"osrng6_s{s:03d}|gen osrng 2025216|1|2|64.0|1|1")

# 3. Period-5 and Period-7 zero-sum periodic binary sources (N = 30 seeds each, L = 2,025,216 bits)
for mode in ["p5_2p10", "p5_1p15", "p7_3p10", "p7_1p18"]:
    for s in range(30):
        jobs.append(f"def6_{mode}_s{s:02d}|gen6 {mode} {s} 2025216|1|2|64.0|1|1")

# 4. 3-bit symbol digitization (w = 3, k = 8, m_eff = 64.0, L_sym = 675,072 -> 2,025,216 bits, N = 10 seeds each)
for mode in ["pack_w3_zslot3", "pack_w3_p5_2p10"]:
    for s in range(10):
        jobs.append(f"def6_{mode}_s{s:02d}|gen6 {mode} {s} 675072|3|8|64.0|1|1")

# 5. CAMC counterexample (Reviewer 2: p_3=p_7=0.15) & Long-Lag D=198 separation vs H_original (w=4, k=10, L=1,000,000, N=20 seeds)
for s in range(20):
    jobs.append(f"camc6_iid37_nat_s{s:02d}|gen6 sym_iid_c37 nat {s} 1000000|4|10|42.947293|1|1")
    jobs.append(f"camc6_lag198_nat_r50_s{s:02d}|gen6 sym_lag198_sym nat 0.50 {s} 1000000|4|10|42.947293|1|1")
    jobs.append(f"camc6_lag198_xs3_r50_s{s:02d}|gen6 sym_lag198_sym xs3 0.50 {s} 1000000|4|10|54.916109|1|1")

# Also w=3, k=6 (w | 6 -> m_eff = 36.0 exact!) analogous biased IID source to illustrate w|6 exact P_NU bound vs w nmid 6 (N=10 seeds)
# Wait: let's stick to clean, focused experiments so Table 2 stays crystal clear!

# 6. XSMB within-tier no-duplicate rejection-sampled reference ensembles (M = 30 seeds each)
for s in range(30):
    jobs.append(f"xdedup_full_nat_s{s:02d}|gen6 xsmb_dedup nat {s} 7884 full|4|10|42.947293|1|1")
    jobs.append(f"xdedup_full_xs3_s{s:02d}|gen6 xsmb_dedup xs3 {s} 7884 full|4|10|54.916109|1|1")
    jobs.append(f"xdedup_full_opt_s{s:02d}|gen6 xsmb_dedup opt {s} 7884 full|4|10|59.241956|1|1")
    jobs.append(f"xdedup_pre2017_nat_s{s:02d}|gen6 xsmb_dedup nat {100+s} 4345 full|4|10|42.947293|1|1")
    jobs.append(f"xdedup_post2017_nat_s{s:02d}|gen6 xsmb_dedup nat {200+s} 3539 full|4|10|42.947293|1|1")
    for cidx in range(5):
        jobs.append(f"xdedup_c{cidx}_s{s:02d}|gen6 xsmb_dedup nat {s} 7884 c{cidx}|4|10|42.947293|1|1")

out_path = os.path.join(WORK, 'jobs_v6.txt')
with open(out_path, 'w', encoding='utf-8', newline='\n') as f:
    for j in jobs:
        f.write(j + '\n')
print(f"Wrote {len(jobs)} jobs to {out_path}")
