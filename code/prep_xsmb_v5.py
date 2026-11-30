# -*- coding: utf-8 -*-
"""Prepare methodologically clean XSMB Case Study binary inputs for V5:
1. True live broadcast chronological order of XSMB:
   Giai Nhat (1x5) -> Giai Nhi (2x5) -> Giai Ba (6x5) -> Giai Tu (4x4) ->
   Giai Nam (6x4) -> Giai Sau (3x3) -> Giai Bay (4x2) -> Giai Dac Biet (1x5).
2. Three 4-bit codebooks on identical 843,588 decimal sequence:
   - Natural BCD {0..9}
   - Excess-3 BCD {3..12} (bit-balanced optimal)
   - Unconstrained Optimal C* = {0, 1, 2, 3, 5, 6, 7, 10, 14, 15}
3. De-multiplexed individual physical cages C_4 (10k), C_3 (1k), C_2 (100), C_1 (10), C_0 (1)
   with zero cross-cage mixing and zero rejection-sampling deletion jitter!
4. Pre-2017 (2005-2016) vs Post-2017 (2017-2026 pneumatic cage era) split.
"""
import os
import numpy as np
import pandas as pd

REPO_ROOT = os.environ.get('NIST90B_ROOT', os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
CSV_PATH = os.path.join(REPO_ROOT, 'data_and_eval', 'xsmb_2005_2026.csv')
if not os.path.exists(CSV_PATH):
    CSV_PATH = os.path.join(REPO_ROOT, 'data', 'xsmb_2005_2026.csv')
OUT_DIR = os.path.join('.', 'inputs')

OPT_MAP = np.array([0, 1, 2, 3, 5, 6, 7, 10, 14, 15], dtype=np.uint8)
XS3_MAP = np.arange(3, 13, dtype=np.uint8)

def extract_streams(df):
    # True XSMB live broadcast order!
    order = (
        ['prize1'] +
        [f'prize2_{i}' for i in range(1, 3)] +
        [f'prize3_{i}' for i in range(1, 7)] +
        [f'prize4_{i}' for i in range(1, 5)] +
        [f'prize5_{i}' for i in range(1, 7)] +
        [f'prize6_{i}' for i in range(1, 4)] +
        [f'prize7_{i}' for i in range(1, 5)] +
        ['special']
    )
    ln = {'prize7': 2, 'prize6': 3, 'prize5': 4, 'prize4': 4,
          'prize3': 5, 'prize2': 5, 'prize1': 5, 'special': 5}

    def fam(col):
        for k in ln:
            if col.startswith(k):
                return k
        raise KeyError(col)

    all_cols = []
    cage_cols = {0: [], 1: [], 2: [], 3: [], 4: []}  # power of 10 -> list of (N,) arrays
    for c in order:
        nd = ln[fam(c)]
        vals = df[c].to_numpy(np.int64)
        for p in range(nd - 1, -1, -1):  # high place value -> units
            dig = ((vals // (10 ** p)) % 10).astype(np.uint8)
            all_cols.append(dig)
            cage_cols[p].append(dig)

    full_stream = np.stack(all_cols, axis=1).reshape(-1)
    cages = {p: np.stack(cage_cols[p], axis=1).reshape(-1) for p in range(5)}
    return full_stream, cages

def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    df = pd.read_csv(CSV_PATH)
    df['dt'] = pd.to_datetime(df['date'])
    df = df.sort_values('dt').reset_index(drop=True)

    full_dig, cages = extract_streams(df)
    assert full_dig.size == 7884 * 107

    # Save 3 codebooks of full true-order decimal stream
    full_dig.tofile(os.path.join(OUT_DIR, 'xsmb_true_nat.bin'))
    XS3_MAP[full_dig].tofile(os.path.join(OUT_DIR, 'xsmb_true_xs3.bin'))
    OPT_MAP[full_dig].tofile(os.path.join(OUT_DIR, 'xsmb_true_opt.bin'))

    # Save 5 de-multiplexed physical cage streams (natural symbols 0..9)
    for p, arr in cages.items():
        arr.tofile(os.path.join(OUT_DIR, f'xsmb_cage{p}.bin'))
        print(f"Cage C_{p} (10^{p} place): {arr.size:7d} digits ({arr.size // 7884} spins/draw)")

    # Save Pre-2017 vs Post-2017 split
    df_pre = df[df['dt'] < '2017-01-01']
    df_post = df[df['dt'] >= '2017-01-01']
    pre_dig, _ = extract_streams(df_pre)
    post_dig, _ = extract_streams(df_post)
    pre_dig.tofile(os.path.join(OUT_DIR, 'xsmb_pre2017_nat.bin'))
    post_dig.tofile(os.path.join(OUT_DIR, 'xsmb_post2017_nat.bin'))
    print(f"Pre-2017 ({len(df_pre)} draws): {pre_dig.size} digits | Post-2017 ({len(df_post)} draws): {post_dig.size} digits")

if __name__ == '__main__':
    main()
