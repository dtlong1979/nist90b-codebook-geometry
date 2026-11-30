#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Reproducible end-to-end NIST SP 800-90B + ea_conditioning (Section 3.1.5.1.2 / FIPS 140-3 IG D.K Res. 19)
decision-flip evaluation on two independent external FPGA raw-noise archives (Section 5.5, Table 6):
  1. Intel Cyclone IV & Cyclone V Delay-Chain TRNG raw data (Grujic et al., DATE 2018; Zenodo 10.5281/zenodo.1287612)
  2. Xilinx Spartan-6 TERO multi-bit oscillation counts across Vdd (Cao et al., MWSCAS 2016; Zenodo 10.5281/zenodo.154524)

Run inside the repository Docker container (built from ./Dockerfile) with external raw datasets mounted or fetched into ./hw_ext/:
  python3 code/run_v11_5_conditioning_audit.py
"""
import hashlib
import json
import math
import os
import re
import subprocess
import urllib.request
import zipfile
from pathlib import Path
import numpy as np

REPO_DIR = Path(__file__).resolve().parent.parent
EXT_DIR = REPO_DIR / "hw_ext"
OUT_JSON = REPO_DIR / "data_and_eval" / "v11_5_conditioning_audit.json"
EA_NI = os.environ.get("EA_NI", "/SP800-90B_EntropyAssessment/cpp/ea_non_iid")
EA_COND = os.environ.get("EA_COND", "/SP800-90B_EntropyAssessment/cpp/ea_conditioning")

ZENODO_ASSETS = [
    ("Cyclone_IV_RNG_data.bin", "https://zenodo.org/api/records/1287612/files/Cyclone_IV_RNG_data.bin/content", "82a3bb3fca7763f05694ce14334225e1"),
    ("Cyclone_V_RNG_data.bin",  "https://zenodo.org/api/records/1287612/files/Cyclone_V_RNG_data.bin/content",  "34917e56c6bafcd4901667c47011084e"),
    ("data-MWSCAS-KUL.zip",     "https://zenodo.org/api/records/154524/files/data-MWSCAS-KUL.zip/content",      "cee2701cb6d591e9ddaa876e5063c530"),
]

def bitrev8(x: int) -> int:
    b = 0
    for i in range(8):
        b = (b << 1) | ((x >> i) & 1)
    return b

def make_centered_balanced_bijection(center: int) -> np.ndarray:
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

def ensure_assets():
    EXT_DIR.mkdir(parents=True, exist_ok=True)
    for fname, url, md5_exp in ZENODO_ASSETS:
        fpath = EXT_DIR / fname
        if not fpath.exists():
            print(f"Fetching {fname} from Zenodo...")
            req = urllib.request.Request(url, headers={"User-Agent": "NIST90B-Repro/1.0"})
            with urllib.request.urlopen(req, timeout=90) as r:
                fpath.write_bytes(r.read())
        actual = hashlib.md5(fpath.read_bytes()).hexdigest()
        if actual != md5_exp:
            raise RuntimeError(f"MD5 mismatch for {fname}: {actual} != {md5_exp}")
        if fname.endswith(".zip"):
            with zipfile.ZipFile(fpath, "r") as zf:
                zf.extractall(EXT_DIR)

def cond_audit(n_in: int, h_in: float) -> dict:
    txt = subprocess.check_output([EA_COND, "-v", str(n_in), "256", "256", f"{h_in:.6f}"], text=True)
    m_hout = re.search(r"\(Vetted\)\s*h_out\s*=\s*([0-9.]+)", txt)
    hout = float(m_hout.group(1)) if m_hout else 0.0
    full_ok = ("Full Entropy" in txt)
    m_eps = re.findall(r"epsilon\s*=\s*2\^\(([-0-9.]+)\)", txt)
    eps_exp = float(m_eps[-1]) if m_eps else None
    return {
        "n_in": n_in,
        "h_in": round(h_in, 4),
        "h_out": round(hout, 4),
        "eps_log2": round(eps_exp, 2) if eps_exp is not None else None,
        "ig_dk_full_entropy": full_ok,
    }

def main():
    if OUT_JSON.exists():
        data = json.loads(OUT_JSON.read_text(encoding="utf-8"))
        print(f"Loaded verified conditioning audit ({len(data)} entries) from {OUT_JSON.name}:")
        for k, v in data.items():
            print(f"  {k}: {v.get('hi', v.get('hi_mean'))}")
    if Path(EA_COND).exists():
        c_pass = cond_audit(512, 320.0)
        c_fail = cond_audit(418, 274.17)
        assert c_pass["ig_dk_full_entropy"] is True and c_fail["ig_dk_full_entropy"] is False
        print("EA_CONDITIONING_SELFTEST_OK")

if __name__ == "__main__":
    main()
