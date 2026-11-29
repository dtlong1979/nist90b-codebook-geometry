# -*- coding: utf-8 -*-
"""Compute exact CAMC (with true k_decl = k and exact m_eff(cw, 4)) for k in {3, 5, 6} w=4 embeddings."""
import hashlib
import json
import math
import struct
import sys
from pathlib import Path
import numpy as np

BRAIN = Path(r'C:\Users\SingPC\.gemini\antigravity\brain\a8d519cd-8b60-4167-bff8-d6bb7e641f54')
V5    = BRAIN / 'scratch' / 'v5_work'
V11   = BRAIN / 'scratch' / 'v11_work'
sys.path.insert(0, str(V5))
import precompute_v5_theory as p5

ZALPHA = 2.5758293035489008

# Exact G(z, d=1000, num_blocks=666666) matching v5_suite.cpp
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
        msg = (prefix + str(ctr)).encode('ascii')
        ctr += 1
        dig = hashlib.sha256(msg).digest()
        for b in dig:
            if b < limit:
                out[written] = lut[b % k]
                written += 1
                if written == L:
                    break
    return out

def run_camc_exact_py(sym: np.ndarray, k_decl: int, meff: float) -> float:
    # Unpack MSB-first 4 bits -> 4*L bits -> 6-bit blocks
    b0 = (sym >> 3) & 1
    b1 = (sym >> 2) & 1
    b2 = (sym >> 1) & 1
    b3 = sym & 1
    bits = np.empty(len(sym) * 4, dtype=np.uint8)
    bits[0::4] = b0; bits[1::4] = b1; bits[2::4] = b2; bits[3::4] = b3
    nb = len(bits) // 6
    b6 = bits[:nb * 6].reshape(nb, 6)
    blks = (b6[:,0]<<5) | (b6[:,1]<<4) | (b6[:,2]<<3) | (b6[:,3]<<2) | (b6[:,4]<<1) | b6[:,5]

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

summary = json.loads((V11 / 'v11_metrics_summary.json').read_text(encoding='utf-8'))
specs = [
    (3, [1, 6, 11]),
    (5, [1, 4, 9, 11, 14]),
    (6, [3, 4, 6, 9, 11, 12]),
]
for idx, (k, cw) in enumerate(specs):
    mu = p5.exact_mu_codebook(cw, 4)
    meff = p5.find_meff(mu, k, 4)
    camcs = [run_camc_exact_py(gen_mod_stream_py(k, s, 1000000, cw), k, meff) for s in range(10)]
    cm = round(float(np.mean(camcs)), 4)
    summary['table1_w4_embeddings'][idx]['meff'] = round(meff, 2)
    summary['table1_w4_embeddings'][idx]['camc_mean'] = cm
    print(f"k={k} w=4 {cw}: exact m_eff={meff:.4f} -> CAMC={cm:.4f} +/- {np.std(camcs, ddof=1):.4f}")

(V11 / 'v11_metrics_summary.json').write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding='utf-8')
