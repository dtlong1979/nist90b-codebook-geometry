#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Interactive / CLI Standalone Demo (No External Hardware Required):
  1. Live CPU timing-jitter harvesting -> reg6 vs. raw8 vs. 1-line lut8[x] -> SHA-256 TLS 1.3 / SSH key provisioning
  2. Live SP 800-90B Sec. 4.4 RCT/APT blind-spot demonstration vs. tuning-free PB-Chernoff pre-screen
"""
from __future__ import annotations

import hashlib
import math
import shutil
import subprocess
import tempfile
import time
from pathlib import Path
import numpy as np


def make_lut8(center: int = 128) -> np.ndarray:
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


def harvest_live_jitter(n_samples: int = 40000) -> tuple[np.ndarray, str]:
    here = Path(__file__).resolve().parent
    cpp_src = here / "src" / "collect_jent_d2.cpp"
    gpp = shutil.which("g++") or shutil.which("clang++")
    if gpp and cpp_src.exists():
        with tempfile.TemporaryDirectory() as td:
            exe = Path(td) / ("jent_demo.exe" if shutil.which("cmd") else "jent_demo")
            out_bin = Path(td) / "live.bin"
            r = subprocess.run([gpp, "-O2", "-std=c++17", "-pthread", str(cpp_src), "-o", str(exe)], capture_output=True)
            if r.returncode == 0:
                r2 = subprocess.run([str(exe), "64", "2", str(out_bin), "0", str(n_samples)], capture_output=True)
                if r2.returncode == 0 and out_bin.exists():
                    return np.fromfile(out_bin, dtype=np.uint8), "Native C++17 RDTSCP (256 KB buffer)"

    # Pure-Python high-resolution instruction/memory timing fallback
    buf = bytearray((i * 131 + 17) & 0xFF for i in range(65536))
    out = []
    idx = 0
    prev_t = time.perf_counter_ns()
    prev_d1 = prev_d2 = 0
    warm = 1000
    while len(out) < n_samples:
        for j in range(32):
            idx = (idx + buf[idx & 65535] * 65 + 64) & 65535
            buf[idx] = ((buf[idx] << 1) | (buf[idx] >> 7) ^ j) & 0xFF
        now_t = time.perf_counter_ns()
        d1 = (now_t - prev_t) >> 4
        prev_t = now_t
        d2 = d1 - prev_d1
        d3 = d2 - prev_d2
        prev_d1, prev_d2 = d1, d2
        if d1 == 0 or d2 == 0 or d3 == 0:
            continue
        c = max(0, min(255, 128 + d2))
        if warm > 0:
            warm -= 1
        else:
            out.append(c)
    return np.asarray(out, dtype=np.uint8), "Python perf_counter_ns fallback"


def maurer_6bit_xbar(bits: np.ndarray, d0: int = 1000) -> float:
    nb = len(bits) // 6
    if nb <= d0 + 10:
        return 0.0
    weights = np.array([32, 16, 8, 4, 2, 1], dtype=np.int32)
    blks = bits[: nb * 6].reshape(nb, 6).dot(weights)
    last = [-1] * 64
    for n in range(d0):
        last[int(blks[n])] = n
    logs = []
    for n in range(d0, nb):
        b = int(blks[n])
        prev = last[b]
        last[b] = n
        d = (n - prev) if prev >= 0 else (n + 1)
        logs.append(math.log2(d))
    return float(np.mean(logs))


def apt_cutoff_binary(h_bits: float, alpha: float = 2**-20) -> int:
    W = 1024
    n = W - 1
    p = 2.0 ** (-h_bits)
    tail = 0.0
    log_p, log_q, lg_n1 = math.log(p), math.log(1.0 - p), math.lgamma(n + 1)
    for k in range(n, -1, -1):
        lp = lg_n1 - math.lgamma(k + 1) - math.lgamma(n - k + 1) + k * log_p + (n - k) * log_q
        tail += math.exp(lp)
        if tail > alpha:
            return k + 2
    return W


def pb_chernoff_order(bits: np.ndarray, order_i: int) -> tuple[float, int, int]:
    n = len(bits)
    q_gate = max(35, math.ceil(8.0 * math.log(order_i * (2**order_i) / 0.005)))
    weights = (1 << np.arange(order_i - 1, -1, -1)).astype(np.int64)
    best_q, best_m = 0, n // order_i
    for phi in range(order_i):
        m = (n - phi) // order_i
        blks = bits[phi : phi + m * order_i].reshape(m, order_i).dot(weights)
        cnts = np.bincount(blks, minlength=1 << order_i)
        q_phi = int(cnts.max())
        if q_phi * best_m > best_q * m:
            best_q, best_m = q_phi, m
    if best_q < q_gate:
        return 1.0, best_q, q_gate
    p_hat = best_q / best_m
    p_u = min(1.0, p_hat + 2.5758293035489004 * math.sqrt(p_hat * (1.0 - p_hat) / best_m))
    return -math.log2(p_u) / order_i, best_q, q_gate


def main() -> None:
    print("=" * 74)
    print("PART 1: LIVE CPU TIMING-JITTER ENCODING & TLS 1.3 / SSH KEY PROVISIONING")
    print("=" * 74)
    raw8, src_label = harvest_live_jitter(40000)
    print(f"Collected {len(raw8):,} live timing-jitter samples via: {src_label}")

    d2 = raw8.astype(np.int32) - 128
    reg6 = np.clip(32 + d2, 0, 63).astype(np.uint8)
    lut = make_lut8(128)
    lut8 = lut[raw8]

    reg6_bits = np.unpackbits(reg6[:, None], axis=1)[:, 2:].reshape(-1)
    raw8_bits = np.unpackbits(raw8)
    lut8_bits = np.unpackbits(lut8)

    for label, bstream, n_sym, w in [
        ("6-bit clamped reg6 (T=1)", reg6_bits, 353, 6),
        ("8-bit carry-128 raw8    ", raw8_bits, 153, 8),
        ("8-bit 1-line lut8[x]    ", lut8_bits, 147, 8),
    ]:
        rho = float(np.mean(bstream))
        xbar = maurer_6bit_xbar(bstream)
        n_blk = math.ceil((n_sym * w + 65) / 512)
        print(f"  {label} | ones={rho:.4f} | 6-bit X_bar={xbar:.4f} | ref budget={n_sym} loops ({n_blk} SHA-256 blks)")

    t0 = time.perf_counter()
    seeds = [hashlib.sha256(lut8[i * 147 : (i + 1) * 147].tobytes()).digest() for i in range(200)]
    try:
        from cryptography.hazmat.primitives.asymmetric import ed25519, x25519
        for s in seeds:
            _ = x25519.X25519PrivateKey.from_private_bytes(s)
            _ = ed25519.Ed25519PrivateKey.from_private_bytes(s)
        dt_ms = (time.perf_counter() - t0) * 1000.0
        print(f"Minted 200 live SHA-256 -> OpenSSL TLS 1.3 X25519 + SSH Ed25519 keypairs in {dt_ms:.2f} ms.\n")
    except ImportError:
        dt_ms = (time.perf_counter() - t0) * 1000.0
        print(f"Minted 200 live SHA-256 256-bit conditioned seeds in {dt_ms:.2f} ms.\n")

    print("=" * 74)
    print("PART 2: SP 800-90B SEC. 4.4 RCT/APT BLIND SPOT VS. PB-CHERNOFF (P = 11)")
    print("=" * 74)
    L = 2025216
    for delta, h_std_ref, h_ub in [(0.10, 0.8557, 0.7609), (0.15, 0.7658, 0.6559)]:
        rng = np.random.default_rng(202611 + int(delta * 100))
        ph = np.arange(L) % 11
        probs = np.where(ph == 10, 0.50, np.where((ph % 2) == 0, 0.50 + delta, 0.50 - delta))
        bits = (rng.random(L) < probs).astype(np.uint8)

        c_rct = 1 + math.ceil(20.0 / h_std_ref)
        c_apt = apt_cutoff_binary(h_std_ref)
        n_win = L // 1024
        wins = bits[: n_win * 1024].reshape(n_win, 1024)
        cnts = np.sum(wins == wins[:, :1], axis=1)
        apt_max = int(cnts.max())
        apt_alarms = int(np.sum(cnts >= c_apt))

        h_pbc, q_obs, q_gate = pb_chernoff_order(bits, 11)
        n_std = math.ceil(320.0 / h_std_ref)
        n_pbc = math.ceil(320.0 / h_pbc)
        print(
            f"  P=11, delta={delta:.2f} | APT alarms={apt_alarms}/{n_win} (max={apt_max} vs cutoff={c_apt}, gap={apt_max - c_apt}) "
            f"| PB-Chernoff count={q_obs}>={q_gate} -> H={h_pbc:.4f}, n_in*h_ub: {n_std*h_ub:.1f} -> {n_pbc*h_ub:.1f} bits"
        )


if __name__ == "__main__":
    main()
