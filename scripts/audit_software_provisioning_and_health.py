#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Reproducible software key-provisioning & SP 800-90B Section 4.4 runtime health-test audit (Section V-E).
Uses relative paths and standard CLI arguments only.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import time
from pathlib import Path
import numpy as np
from cryptography.hazmat.primitives.asymmetric import ed25519, x25519


def make_centered_lut8(center: int = 128) -> np.ndarray:
    def bitrev8(x: int) -> int:
        b = 0
        for i in range(8):
            b = (b << 1) | ((x >> i) & 1)
        return b

    inputs = sorted(range(256), key=lambda x: (abs(x - center), x))
    used, pairs = set(), []
    for wt_dist in range(5):
        cands = [y for y in range(128) if abs(bin(y).count("1") - 4) == wt_dist]
        cands.sort(key=lambda y: bitrev8(y ^ (y >> 3)))
        for y in cands:
            comp = 255 ^ y
            if y not in used and comp not in used:
                used.update((y, comp))
                pairs.extend((y, comp))
    lut = np.zeros(256, dtype=np.uint8)
    for inp, code in zip(inputs, pairs):
        lut[inp] = code
    return lut


def rct_cutoff(h_bits: float, alpha: float = 2**-20) -> int:
    return 1 + math.ceil((-math.log2(alpha)) / h_bits)


def apt_cutoff(h_bits: float, is_binary: bool = True, alpha: float = 2**-20) -> tuple[int, int]:
    W = 1024 if is_binary else 512
    n = W - 1
    p = 2.0 ** (-h_bits)
    if p >= 1.0:
        return W, W
    tail = 0.0
    c_cut = W
    log_p, log_q, lg_n1 = math.log(p), math.log(1.0 - p), math.lgamma(n + 1)
    for k in range(n, -1, -1):
        lp = lg_n1 - math.lgamma(k + 1) - math.lgamma(n - k + 1) + k * log_p + (n - k) * log_q
        tail += math.exp(lp)
        if tail > alpha:
            c_cut = k + 2
            break
    return W, c_cut


def run_rct_and_apt(samples: np.ndarray, h_est: float, is_binary: bool = True) -> dict:
    c_rct = rct_cutoff(h_est)
    W, c_apt = apt_cutoff(h_est, is_binary=is_binary)
    rct_alarms, max_run, cur_run, prev = 0, 1, 1, int(samples[0])
    for x in samples[1:]:
        xi = int(x)
        if xi == prev:
            cur_run += 1
            if cur_run > max_run:
                max_run = cur_run
            if cur_run >= c_rct:
                rct_alarms += 1
                cur_run = 1
        else:
            prev = xi
            cur_run = 1
    n_win = len(samples) // W
    reshaped = samples[: n_win * W].reshape(n_win, W)
    counts = np.sum(reshaped == reshaped[:, :1], axis=1)
    return {
        "H_used": round(h_est, 6),
        "RCT_cutoff_C": c_rct,
        "RCT_max_run": max_run,
        "RCT_alarms": rct_alarms,
        "APT_window_W": W,
        "APT_cutoff_C": c_apt,
        "APT_windows": n_win,
        "APT_max_count": int(counts.max()),
        "APT_sd_count": round(float(counts.std(ddof=1)), 3),
        "APT_alarms": int(np.sum(counts >= c_apt)),
    }


def encode_variants(raw_centered_128: np.ndarray, out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    d2 = raw_centered_128.astype(np.int32) - 128
    reg6 = np.clip(32 + d2, 0, 63).astype(np.uint8)
    off96 = np.clip(96 + d2, 0, 255).astype(np.uint8)
    lut = make_centered_lut8(128)
    lut8 = lut[raw_centered_128]
    (out_dir / "jent_d2_idle_reg6.bin").write_bytes(reg6.tobytes())
    (out_dir / "jent_d2_idle_off96.bin").write_bytes(off96.tobytes())
    (out_dir / "jent_d2_idle_raw8.bin").write_bytes(raw_centered_128.tobytes())
    (out_dir / "jent_d2_idle_lut8.bin").write_bytes(lut8.tobytes())


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--trace", type=Path, default=Path("jent_d2_idle.bin"))
    ap.add_argument("--cyclone5", type=Path, default=Path("hw_ext/Cyclone_V_RNG_data.bin"))
    ap.add_argument("--out", type=Path, default=Path("software_case_study_summary.json"))
    args = ap.parse_args()

    summary: dict = {}
    if args.trace.exists():
        raw = np.fromfile(args.trace, dtype=np.uint8)
        encode_variants(raw, args.out.parent / "encoded_traces")
        t0 = time.perf_counter()
        lut = make_centered_lut8(128)
        encoded = lut[raw[: 1000 * 147]].reshape(1000, 147)
        for i in range(1000):
            seed = hashlib.sha256(encoded[i].tobytes()).digest()
            _ = x25519.X25519PrivateKey.from_private_bytes(seed)
            _ = ed25519.Ed25519PrivateKey.from_private_bytes(seed)
        summary["crypto_1000_keys_ms"] = round((time.perf_counter() - t0) * 1000.0, 3)

    if args.cyclone5.exists():
        cyc5_bits = np.unpackbits(np.fromfile(args.cyclone5, dtype=np.uint8))
        L_WIN = 2025216
        cfgs = [
            ("P5_d10", 5, "10", 0.10, 0.8674),
            ("P7_d10", 7, "10", 0.10, 0.8629),
            ("P11_d10", 11, "10", 0.10, 0.8557),
            ("P11_d15", 11, "15", 0.15, 0.7658),
        ]
        health_rows = []
        for name, P, dtag, delta, h_std in cfgs:
            stream_res = []
            for widx in range(4):
                rng = np.random.default_rng(202600 + P * 100 + int(dtag) * 10 + widx)
                u0 = int(rng.integers(0, P))
                bits = cyc5_bits[widx * L_WIN : (widx + 1) * L_WIN].copy()
                ph = (np.arange(L_WIN) + u0) % P
                ur = rng.random(L_WIN)
                bits[(ph < P - 1) & ((ph % 2) == 0) & (ur < 2.0 * delta)] = 1
                bits[(ph < P - 1) & ((ph % 2) == 1) & (ur < 2.0 * delta)] = 0
                stream_res.append(run_rct_and_apt(bits, h_std, is_binary=True))
            health_rows.append({"config": name, "windows": stream_res})
        summary["mode_d_rct_apt"] = health_rows

    args.out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
