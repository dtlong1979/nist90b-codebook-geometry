# -*- coding: utf-8 -*-
import os

WORK = os.environ.get('NIST90B_WORK', '.')
jobs = []

# 1. Stationary P=5 two-pair amplitude sweep at L = 2,025,216 (N=30 seeds each)
for d_int in [3, 4, 5, 6, 7, 8, 30]:
    d_str = f"0.{d_int:02d}"
    for s in range(30):
        tag = f"def8_stat_p5_2p{d_int:02d}_s{s:02d}"
        jobs.append(f"{tag}|gen6 stat_p5_2p_d {d_str} {s} 2025216|1|2|64.0|1|1")

# 2. Length-contraction verification at L = 8,100,864 (4x length) for delta in {0.04, 0.05} (N=30 seeds each)
for d_int in [4, 5]:
    d_str = f"0.{d_int:02d}"
    for s in range(30):
        tag = f"def8_L8M_stat_p5_2p{d_int:02d}_s{s:02d}"
        jobs.append(f"{tag}|gen6 stat_p5_2p_d {d_str} {s} 8100864|1|2|64.0|1|1")

# 3. Stationary P=8 coset-balanced check (gcd(8,6)=2, (0.6,0.6,0.4,0.4,0.5^4), N=30 seeds at L=2,025,216)
for s in range(30):
    tag = f"def8_stat_p8_2c10_s{s:02d}"
    jobs.append(f"{tag}|gen6 stat_p8_2c10 {s} 2025216|1|2|64.0|1|1")

out_p = os.path.join(WORK, 'jobs_v8.txt')
with open(out_p, 'w', newline='\n', encoding='utf-8') as f:
    for j in jobs:
        f.write(j + '\n')

print(f"Wrote {len(jobs)} V8 jobs to {out_p}")
