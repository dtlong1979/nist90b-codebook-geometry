# -*- coding: utf-8 -*-
"""Build alternative XSMB decimal stream replacing the 11 order-divergent draws
with secondary (minhngoc) within-tier order AND sorted ascending within-tier order
to quantify exact sensitivity of ea_non_iid and CAMC to within-tier listing order!"""
import os
os.chdir(os.environ.get('NIST90B_ROOT', '.'))
import numpy as np
import pandas as pd
import sys
sys.path.insert(0, os.path.join(os.environ.get('NIST90B_ROOT', '.'), 'src'))
sys.path.insert(0, os.environ.get('NIST90B_WORK', '.'))
from collect_sources import load_all
from data import PRIZE_COLS
from prep_xsmb_v5 import extract_streams

OUT_DIR = r'.\inputs'
df = pd.read_csv(os.path.join(os.environ.get('NIST90B_ROOT', '.'), 'data\\xsmb_2005_2026.csv'))
df['dt'] = pd.to_datetime(df['date'])
df = df.sort_values('dt').reset_index(drop=True)

# 1. Secondary archive (minhngoc) order on the 11 order-only divergent draws:
s = load_all()
M = s['daiduong']['data']
X = s['khiemdoan']['data']

df_alt_mn = df.copy()
n_order_only = 0
for idx, row in df_alt_mn.iterrows():
    d = row['date']
    if d in X and d in M and X[d] != M[d]:
        # Check if multiset within every tier is identical!
        tiers = [[0], [1], [2,3], list(range(4,10)), list(range(10,14)), list(range(14,20)), list(range(20,23)), list(range(23,27))]
        same_mset = all(sorted(X[d][t] for t in tr) == sorted(M[d][t] for t in tr) for tr in tiers)
        if same_mset:
            n_order_only += 1
            for ci, col in enumerate(PRIZE_COLS):
                df_alt_mn.at[idx, col] = M[d][ci]

print(f"Found {n_order_only} order-only divergent draws between xoso.com.vn and minhngoc.")
alt_mn_dig, _ = extract_streams(df_alt_mn)
alt_mn_dig.tofile(os.path.join(OUT_DIR, 'xsmb_alt11_mn_nat.bin'))

# 2. Extreme stress test: sort EVERY multi-prize tier ascending across ALL 7,884 draws!
df_sorted = df.copy()
for cols in [['prize2_1','prize2_2'], [f'prize3_{i}' for i in range(1,7)], [f'prize4_{i}' for i in range(1,5)],
             [f'prize5_{i}' for i in range(1,7)], [f'prize6_{i}' for i in range(1,4)], [f'prize7_{i}' for i in range(1,5)]]:
    df_sorted[cols] = np.sort(df_sorted[cols].to_numpy(), axis=1)
sorted_dig, _ = extract_streams(df_sorted)
sorted_dig.tofile(os.path.join(OUT_DIR, 'xsmb_allsorted_nat.bin'))
print("Wrote xsmb_alt11_mn_nat.bin and xsmb_allsorted_nat.bin successfully.")
