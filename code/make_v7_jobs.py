# -*- coding: utf-8 -*-
import os

WORK = os.environ.get('NIST90B_WORK', '.')

jobs = []

# 1. Fixed-phase negative-Delta_mu coprime periodic models (N=30 seeds each, L=2,025,216 bits)
for mode in ['p5_2p15', 'p7_3p15', 'p7_3c10']:
    for s in range(30):
        tag = f"def7_{mode}_s{s:02d}"
        jobs.append(f"{tag}|gen6 {mode} {s} 2025216|1|2|64.0|1|1")

# 2. Strictly stationary random-phase coprime periodic models U ~ Uniform{0..P-1} (N=30 seeds each, L=2,025,216 bits)
for mode in ['stat_p5_1p15', 'stat_p5_2p10', 'stat_p5_2p15',
             'stat_p7_1p18', 'stat_p7_3p10', 'stat_p7_3p15', 'stat_p7_3c10']:
    for s in range(30):
        tag = f"def7_{mode}_s{s:02d}"
        jobs.append(f"{tag}|gen6 {mode} {s} 2025216|1|2|64.0|1|1")

# 3. Matched word-width control w = P = 5 (k=32, L_sym = 405,043 => 2,025,215 bits, N=10 seeds)
for s in range(10):
    tag = f"def7_pack_w5_p5_2p10_s{s:02d}"
    jobs.append(f"{tag}|gen6 pack_w5_p5_2p10 {s} 405043|5|32|64.0|1|1")

out_p = os.path.join(WORK, 'jobs_v7.txt')
with open(out_p, 'w', newline='\n', encoding='utf-8') as f:
    for j in jobs:
        f.write(j + '\n')

print(f"Wrote {len(jobs)} jobs to {out_p}")
