# -*- coding: utf-8 -*-
"""Portable standalone verification of exact k-normalized CAMC for w=4 embeddings (k in {3, 5, 6})."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
import numpy as np

REPO = Path(__file__).resolve().parent.parent
ZALPHA = 2.5758293035489008


def G_exact(z: float, d: int, num_blocks: int) -> float:
    v = num_blocks - d
    bterm = 1.0 - z
    i_arr = np.arange(2, min(num_blocks, 120000), dtype=np.float64)
    bi = bterm ** (i_arr - 1.0)
    ai = np.log2(i_arr) * bi
    ad1 = float(np.sum(ai[:d - 1]))
    rem_i = i_arr[d - 1:]
    rem_ai = ai[d - 1:]
    first_sum = float(np.sum((num_blocks - rem_i) * rem_ai)) + (num_blocks - d) * ad1
    ai_tot = float(np.sum(ai))
    return (1.0 / v) * z * (z * first_sum + (ai_tot - ad1))


def gen_mod_stream_py(k: int, seed: int, L: int, lut: list[int]) -> np.ndarray:
    limit = 256 - (256 % k)
    out = np.empty(L, dtype=np.uint8)
    ctr = 0
    written = 0
    prefix = f"XSKT-90B-V3-MOD-{k}|{seed}|"
    while written < L:
        dig = hashlib.sha256((prefix + str(ctr)).encode("ascii")).digest()
        ctr += 1
        for b in dig:
            if b < limit:
                out[written] = lut[b % k]
                written += 1
                if written == L:
                    break
    return out


def run_camc_exact_py(sym: np.ndarray, k_decl: int, meff: float) -> float:
    bits = np.empty(len(sym) * 4, dtype=np.uint8)
    bits[0::4] = (sym >> 3) & 1
    bits[1::4] = (sym >> 2) & 1
    bits[2::4] = (sym >> 1) & 1
    bits[3::4] = sym & 1
    nb = len(bits) // 6
    b6 = bits[:nb * 6].reshape(nb, 6)
    blks = (b6[:, 0] << 5) | (b6[:, 1] << 4) | (b6[:, 2] << 3) | (b6[:, 3] << 2) | (b6[:, 4] << 1) | b6[:, 5]

    d = 1000
    last_pos = np.zeros(64, dtype=np.int64)
    for i in range(d):
        last_pos[blks[i]] = i + 1
    lgs = np.empty(nb - d, dtype=np.float64)
    for idx in range(d, nb):
        b = blks[idx]
        lgs[idx - d] = math.log2(idx + 1 - last_pos[b])
        last_pos[b] = idx + 1
    v = float(nb - d)
    X = float(np.mean(lgs))
    sigma = 0.5907 * math.sqrt(float(np.sum(lgs * lgs)) / (v - 1.0) - X * X)
    Xp = X - ZALPHA * sigma / math.sqrt(v)
    cap_sym = math.log2(k_decl)
    p_min = 1.0 / meff
    f_pmin = G_exact(p_min, d, nb) + (meff - 1.0) * G_exact((1.0 - p_min) / (meff - 1.0), d, nb)
    if f_pmin <= Xp:
        return cap_sym
    lo, hi = p_min, 1.0
    for _ in range(55):
        mid = 0.5 * (lo + hi)
        fm = G_exact(mid, d, nb) + (meff - 1.0) * G_exact((1.0 - mid) / (meff - 1.0), d, nb)
        if fm > Xp:
            lo = mid
        else:
            hi = mid
    p_star = 0.5 * (lo + hi)
    return min(cap_sym, (cap_sym / math.log2(meff)) * (-math.log2(p_star)))


if __name__ == "__main__":
    specs = [(3, [1, 6, 11], 19.156978), (5, [1, 4, 9, 11, 14], 32.825321), (6, [3, 4, 6, 9, 11, 12], 39.213334)]
    for k, cw, meff in specs:
        camcs = [run_camc_exact_py(gen_mod_stream_py(k, s, 1000000, cw), k, meff) for s in range(10)]
        print(f"k={k} w=4 {cw}: m_eff={meff:.4f} -> CAMC={np.mean(camcs):.4f} +/- {np.std(camcs, ddof=1):.4f}")
