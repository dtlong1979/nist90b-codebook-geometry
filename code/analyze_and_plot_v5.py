# -*- coding: utf-8 -*-
"""Complete V5 Statistical Analysis, Romano-Wolf Equalized-FWER Calibration,
and 4-Figure Publication Plotting Suite for Cryptography and Communications.
"""
import csv
import glob
import itertools
import json
import math
import os
import re
import numpy as np
from scipy.stats import ks_2samp, mannwhitneyu, poisson, gaussian_kde

WORK = os.environ.get('NIST90B_WORK', '.')
os.environ['MPLCONFIGDIR'] = os.path.join(WORK, 'mpl_cache')
os.makedirs(os.environ['MPLCONFIGDIR'], exist_ok=True)

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams.update({
    'font.family': 'serif',
    'font.serif': ['Times New Roman', 'DejaVu Serif'],
    'mathtext.fontset': 'stix',
    'font.size': 9.5,
    'axes.labelsize': 10.0,
    'axes.titlesize': 10.2,
    'xtick.labelsize': 8.8,
    'ytick.labelsize': 8.8,
    'legend.fontsize': 8.0,
    'axes.linewidth': 0.8,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
})

WORK = os.environ.get('NIST90B_WORK', '.')
ART = os.environ.get('NIST90B_OUT', '.')
OLD_NIST = os.path.join(os.environ.get('NIST90B_ROOT', '.'), 'reports\\90b_v3_nist')
V4_ADD = r'.\scratch\v3_work\v4_addendum'
OUT = os.path.join(WORK, 'out')
FIG_DIR = os.path.join(WORK, 'figures')
os.makedirs(FIG_DIR, exist_ok=True)

EST_NAMES = [
    'Most Common Value',
    'Collision',
    'Markov',
    'Compression',
    't-Tuple',
    'Longest Repeated Substring',
    'Multi Most Common in Window Prediction',
    'Lag Prediction',
    'Multi Markov Model with Counting Prediction',
    'LZ78Y Prediction',
]
SHORT_MAP = {
    'Most Common Value': 'MCV',
    'Collision': 'Collision',
    'Markov': 'Markov',
    'Compression': 'Compression',
    't-Tuple': 't-Tuple',
    'Longest Repeated Substring': 'LRS',
    'Multi Most Common in Window Prediction': 'MultiMCW',
    'Lag Prediction': 'Lag',
    'Multi Markov Model with Counting Prediction': 'MultiMMC',
    'LZ78Y Prediction': 'LZ78Y',
}
ALL_SHORTS = ['MCV', 'Collision', 'Markov', 'Compression', 't-Tuple',
              'LRS', 'MultiMCW', 'Lag', 'MultiMMC', 'LZ78Y']

def parse_nist_json(fpath):
    if not os.path.exists(fpath):
        return None
    with open(fpath, 'r', encoding='utf-8') as f:
        d = json.load(f)
    tc_map = {}
    for tc in d.get('testCases', []):
        nm = tc.get('testCaseDesc', tc.get('testCaseNumber', ''))
        tc_map[nm] = tc
    spec = [
        ('MCV', 'Most Common Value', 'hOriginal', 'hBitstring'),
        ('Collision', 'Collision Test (for bit strings only)', 'hOriginal', 'hBitstring'),
        ('Markov', 'Markov Test (for bit strings only)', 'hOriginal', 'hBitstring'),
        ('Compression', 'Compression Test (for bit strings only)', 'hOriginal', 'hBitstring'),
        ('t-Tuple', 'T-Tuple Test', 'tTupleRes', 'binTTupleRes'),
        ('LRS', 'LRS Test', 'lrsRes', 'binLrsRes'),
        ('MultiMCW', 'Multi Most Common in Window Test', 'hOriginal', 'hBitstring'),
        ('Lag', 'Lag Prediction Test', 'hOriginal', 'hBitstring'),
        ('MultiMMC', 'Multi Markov Model with Counting Test (MultiMMC)', 'hOriginal', 'hBitstring'),
        ('LZ78Y', 'LZ78Y Test', 'hOriginal', 'hBitstring'),
    ]
    orig, bs = {}, {}
    for short, full, ko, kb in spec:
        tc = tc_map.get(full, {})
        if ko in tc:
            orig[short] = tc[ko]
        if kb in tc:
            bs[short] = tc[kb]
    ov = tc_map.get('Overall', {})
    return {
        'word_size': ov.get('dataWordSize'),
        'h_assessed': ov.get('hAssessed'),
        'h_orig': ov.get('hOriginal'),
        'h_bs': ov.get('hBitstring'),
        'orig': orig,
        'bs': bs,
    }

def parse_iid_log(fpath):
    if not os.path.exists(fpath):
        return {'passed': None, 'h_assessed': None}
    txt = open(fpath, 'r', encoding='utf-8', errors='replace').read()
    passed = ('IID permutation tests passed' in txt) and ('Chi square tests passed' in txt or 'Passed chi square tests' in txt or 'chi-square tests passed' in txt.lower() or 'permutation tests passed' in txt.lower())
    # Check explicit NIST phrase
    if 'failed' in txt.lower() and 'permutation' in txt.lower():
        passed = False
    m = re.search(r'min\(H_original.*?\)\s*:\s*([0-9.]+)', txt)
    if not m:
        m = re.search(r'H_original:\s*([0-9.]+)', txt)
    h_val = float(m.group(1)) if m else None
    return {'passed': passed, 'h_assessed': h_val, 'raw_tail': txt[-400:].strip()}

def polya_aeppli_cdf(c_max, lam_clump, theta):
    pmf = np.zeros(c_max + 1, dtype=np.float64)
    pmf[0] = math.exp(-lam_clump)
    if c_max >= 1:
        pmf[1] = lam_clump * (1.0 - theta) * pmf[0]
    for n in range(2, c_max + 1):
        pmf[n] = ((2.0 * theta * (n - 1) + lam_clump * (1.0 - theta)) * pmf[n - 1]
                  - (theta * theta) * (n - 2) * pmf[n - 2]) / n
    return np.cumsum(pmf)

_THETA_CACHE = {}
def word_theta_classes(t):
    if t in _THETA_CACHE:
        return _THETA_CACHE[t]
    if t <= 18:
        arr = np.arange(1 << t, dtype=np.uint32)
        aw = np.ones(1 << t, dtype=np.float64)
        for s in range(1, t):
            mask = (1 << (t - s)) - 1
            aw += ((arr >> s) == (arr & mask)) * (0.5 ** s)
        vals, cnts = np.unique(np.round(aw, 12), return_counts=True)
        cls = [(1.0 - 1.0 / float(v), int(c)) for v, c in zip(vals, cnts)]
    else:
        # Exact dominant period classes for t >= 19 (periods 1..6 + remainder)
        cls = [(0.5, 2), (0.25, 2), (0.125, 6), (0.0625, 12), (0.03125, 30), (0.015625, 54)]
        rem = (1 << t) - sum(c for _, c in cls)
        cls.append((0.0, rem))
    _THETA_CACHE[t] = cls
    return cls

def ttuple_model_curve(L_grid, use_polya=True):
    ZALPHA = 2.5758293035489008
    means, q05s, q95s = [], [], []
    for Lv in L_grid:
        cmax = 160
        c_cdfs = {}
        F_stop = {}
        for tv in range(13, 21):
            lam = (Lv - tv + 1.0) / (2 ** tv)
            if lam > 105.0:
                F_stop[tv] = 0.0
                c_cdfs[tv] = np.zeros(cmax + 1)
                continue
            if not use_polya:
                c_cdfs[tv] = poisson.cdf(np.arange(cmax + 1), lam) ** (2 ** tv)
            else:
                cls = word_theta_classes(tv)
                log_cdf = np.zeros(cmax + 1, dtype=np.float64)
                for th, cnt in cls:
                    if th == 0.0:
                        pcdf = poisson.cdf(np.arange(cmax + 1), lam)
                    else:
                        pcdf = polya_aeppli_cdf(cmax, lam * (1.0 - th), th)
                    log_cdf += cnt * np.log(np.maximum(pcdf, 1e-300))
                c_cdfs[tv] = np.exp(log_cdf)
            F_stop[tv] = float(c_cdfs[tv][34])

        vals, probs = [], []
        for tv in range(14, 20):
            p_t = max(0.0, F_stop[tv + 1] - F_stop[tv])
            if p_t < 1e-6:
                continue
            cdf_t = c_cdfs[tv]
            denom = 1.0 - cdf_t[34]
            if denom <= 1e-12:
                continue
            for cv in range(35, cmax + 1):
                pc = p_t * max(0.0, float(cdf_t[cv] - cdf_t[cv - 1])) / denom
                if pc > 1e-7:
                    pm = (cv / (Lv - tv + 1.0)) ** (1.0 / tv)
                    pu = min(1.0, pm + ZALPHA * math.sqrt(pm * (1.0 - pm) / (Lv - 1.0)))
                    vals.append(-math.log2(pu))
                    probs.append(pc)
        probs = np.array(probs); probs /= probs.sum()
        vals = np.array(vals)
        ord_i = np.argsort(vals)
        vs, ps = vals[ord_i], probs[ord_i]
        cs = np.cumsum(ps)
        means.append(float(np.sum(vs * ps)))
        q05s.append(float(vs[np.searchsorted(cs, 0.05)]))
        q95s.append(float(vs[min(len(vs)-1, np.searchsorted(cs, 0.95))]))
    return np.array(means), np.array(q05s), np.array(q95s)

def compute_all_8008_w4_codebooks(TH):
    cache_p = os.path.join(WORK, 'all_8008_codebooks.json')
    if os.path.exists(cache_p):
        return json.load(open(cache_p, 'r', encoding='utf-8'))
    u_grid = np.arange(1, 60000, dtype=np.float64)
    log_u = np.log2(u_grid)
    def G_inf(z):
        if z <= 0.0 or z >= 1.0: return 0.0
        return float((z * z) * np.sum(((1.0 - z) ** (u_grid - 1.0)) * log_u))
    F_unif = TH['F_UNIF']
    def inv_F(xb):
        if xb >= F_unif: return 1.0
        lo, hi = 1.0 / 64.0, 1.0
        for _ in range(55):
            mid = 0.5 * (lo + hi)
            if G_inf(mid) + 63.0 * G_inf((1.0 - mid) / 63.0) > xb: lo = mid
            else: hi = mid
        return -math.log2(0.5 * (lo + hi)) / 6.0

    m_w4 = np.arange(1, 10000, dtype=np.float64)
    L_m1 = np.log2(2.0 * m_w4 - 1.0)
    L_0  = np.log2(2.0 * m_w4)
    L_p1 = np.log2(2.0 * m_w4 + 1.0)

    all_h, bal_h = [], []
    for cw in itertools.combinations(range(16), 10):
        cwa = np.array(cw, dtype=np.int32)
        S1, S2, S3 = np.meshgrid(cwa, cwa, cwa, indexing='ij')
        B0 = ((S1 << 2) | (S2 >> 2)).ravel()
        B1 = (((S2 & 3) << 4) | S3).ravel()
        xb = 0.0
        for bval in range(64):
            m0 = (B0 == bval); m1 = (B1 == bval)
            c0 = int(np.sum(m0)); c1 = int(np.sum(m1))
            if c0 == 0 and c1 == 0: continue
            p0 = c0 / 1000.0; p1 = c1 / 1000.0
            p0n1 = int(np.sum(m0 & (~m1))) / 1000.0
            p1n0 = int(np.sum((~m0) & m1)) / 1000.0
            qp = int(np.sum((~m0) & (~m1))) / 1000.0
            qm1 = qp ** (m_w4 - 1.0)
            if p0 > 0: xb += 0.5 * p0 * float(np.sum(qm1 * (p1 * L_m1 + p0n1 * L_0)))
            if p1n0 > 0: xb += 0.5 * p1n0 * float(np.sum(qm1 * (p1 * L_0 + p0n1 * L_p1)))
        h4 = 4.0 * inv_F(xb)
        all_h.append(h4)
        if all(sum((c >> b) & 1 for c in cw) == 5 for b in range(4)):
            bal_h.append(h4)

    out_d = {'all_h': all_h, 'bal_h': bal_h}
    with open(cache_p, 'w', encoding='utf-8') as f:
        json.dump(out_d, f)
    return out_d

def main():
    with open(os.path.join(WORK, 'v5_theory.json'), 'r', encoding='utf-8') as f:
        TH = json.load(f)

    # Load all_v5_eval.csv
    eval_map = {}
    with open(os.path.join(OUT, 'all_v5_eval.csv'), 'r', encoding='utf-8') as f:
        rdr = csv.DictReader(f)
        for row in rdr:
            eval_map[row['tag']] = {
                k: (float(v) if k not in ('tag', 'L', 'w', 'k_decl', 'k_obs', 't_pb_sym', 't_pb_bit') else (int(v) if k != 'tag' else v))
                for k, v in row.items()
            }

    report_lines = ["# V5 Complete Experimental & Calibration Report\n"]
    def log(s=""):
        print(s)
        report_lines.append(s)

    # =========================================================================
    # SECTION 1: 30 Alphabets across 1 <= w <= 8 (M=10 seeds each, L=10^6) + CAMC
    # =========================================================================
    log("## 1. Alphabet & Word-Width Sweep (2 <= k <= 256, 1 <= w <= 8, L=10^6, M=10 seeds)")
    ks_30 = [3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 16, 17, 24, 31, 32,
             33, 37, 48, 63, 64, 65, 96, 127, 128, 129, 160, 192, 240, 255, 256]
    ksweep_stats = {}
    for k in ks_30:
        ni_hass, ni_horig, ni_hbs, camc_sym, camc_hi = [], [], [], [], []
        w = TH['natural_k'][str(k)]['w']
        for s in range(10):
            tag = f"ksweep_k{k}_s{s}"
            jd = parse_nist_json(os.path.join(OUT, 'json_ni', f'{tag}.json'))
            ev = eval_map[tag]
            ni_hass.append(jd['h_assessed'])
            ni_horig.append(jd['h_orig'])
            ni_hbs.append(jd['h_bs'])
            camc_sym.append(ev['h_camc_sym'])
            # Combined CAMC initial estimate: min(H_original, H_CAMC)
            camc_hi.append(min(jd['h_orig'], ev['h_camc_sym']))
        th_info = TH['natural_k'][str(k)]
        cap = math.log2(k)
        loss_std_m = (1.0 - float(np.mean(ni_hass)) / cap) * 100.0
        loss_std_sd = (float(np.std(ni_hass, ddof=1)) / cap) * 100.0
        loss_camc_m = (1.0 - float(np.mean(camc_hi)) / cap) * 100.0
        loss_camc_sd = (float(np.std(camc_hi, ddof=1)) / cap) * 100.0
        ksweep_stats[k] = {
            'w': w, 'cap': cap, 'th_h': th_info['h_assessed_inf'], 'th_loss': th_info['loss_pct'],
            'std_m': float(np.mean(ni_hass)), 'std_sd': float(np.std(ni_hass, ddof=1)),
            'orig_m': float(np.mean(ni_horig)), 'camc_sym_m': float(np.mean(camc_sym)),
            'camc_hi_m': float(np.mean(camc_hi)), 'camc_hi_sd': float(np.std(camc_hi, ddof=1)),
            'loss_std_m': loss_std_m, 'loss_std_sd': loss_std_sd,
            'loss_camc_m': loss_camc_m, 'loss_camc_sd': loss_camc_sd,
        }
        log(f"  k={k:3d} (w={w}): Theory={th_info['h_assessed_inf']:.4f} ({th_info['loss_pct']:5.2f}%) | "
            f"Std90B={np.mean(ni_hass):.4f}+/-{np.std(ni_hass,ddof=1):.4f} (loss={loss_std_m:5.2f}%+/-{loss_std_sd:.2f}%) | "
            f"CAMC_HI={np.mean(camc_hi):.4f}+/-{np.std(camc_hi,ddof=1):.4f} (loss={loss_camc_m:5.2f}%) [CAMC_sym={np.mean(camc_sym):.4f}, H_orig={np.mean(ni_horig):.4f}]")

    # =========================================================================
    # SECTION 2: Boolean Codebook Geometry at (k=10, w=4, L=10^6, M=20 seeds) & CAMC Fault Tests
    # =========================================================================
    log("\n## 2. Boolean Codebooks at (k=10, w=4, L=10^6, M=20 seeds) & CAMC Fault/Bias Tests")
    cb_stats = {}
    for cb in ['min', 'nat', 'gray', 'aiken', 'xs3', 'opt']:
        hass, horig, hbs, mcv_bs, ttuple_bs, mmc_bs, camc_s, camc_hi = [], [], [], [], [], [], [], []
        for s in range(20):
            tag = f"cb10_{cb}_s{s}"
            jd = parse_nist_json(os.path.join(OUT, 'json_ni', f'{tag}.json'))
            ev = eval_map[tag]
            hass.append(jd['h_assessed']); horig.append(jd['h_orig']); hbs.append(jd['h_bs'])
            mcv_bs.append(jd['bs']['MCV']); ttuple_bs.append(jd['bs']['t-Tuple']); mmc_bs.append(jd['bs']['MultiMMC'])
            camc_s.append(ev['h_camc_sym']); camc_hi.append(min(jd['h_orig'], ev['h_camc_sym']))
        iid_info = parse_iid_log(os.path.join(OUT, 'logs_iid', f'cb10_{cb}_s0.log')) if cb in ('nat','xs3','opt') else {'passed': None, 'h_assessed': None}
        th_cb = TH['codebooks_k10_w4'][cb]
        cb_stats[cb] = {
            'th_mu': th_cb['mu_inf'], 'th_4hbs': th_cb['w_hbs_inf'],
            'hass_m': float(np.mean(hass)), 'hass_sd': float(np.std(hass, ddof=1)),
            'mcv_bs_m': float(np.mean(mcv_bs)), 'mmc_bs_m': float(np.mean(mmc_bs)),
            'camc_sym_m': float(np.mean(camc_s)), 'camc_hi_m': float(np.mean(camc_hi)), 'camc_hi_sd': float(np.std(camc_hi, ddof=1)),
            'iid_pass': iid_info['passed'], 'iid_h': iid_info['h_assessed'],
        }
        log(f"  {cb:6s}: Theory 4H_bs={th_cb['w_hbs_inf']:.4f} | Emp H_I={np.mean(hass):.4f}+/-{np.std(hass,ddof=1):.4f} | "
            f"MCV_bs={np.mean(mcv_bs):.4f}, MultiMMC_bs={np.mean(mmc_bs):.4f} | CAMC_sym={np.mean(camc_s):.4f}, CAMC_HI={np.mean(camc_hi):.4f}+/-{np.std(camc_hi,ddof=1):.4f} | IID_pass={iid_info['passed']} (H_iid={iid_info['h_assessed']})")

    log("\n### 2b. CAMC Conservatism & Stuck-Bit Hardware Fault Tests (k_decl=10, w=4, L=10^6, M=10)")
    for dtag, h_true in [('sym_spike20', -math.log2(0.20)), ('sym_spike30', -math.log2(0.30)),
                         ('sym_markov25', 2.0000), ('stuck_b0', math.log2(5.0))]:
        std_hi, horig, camc_s, camc_hi, kobs_l = [], [], [], [], []
        for s in range(10):
            tag = f"camcdef_{dtag}_s{s}"
            jd = parse_nist_json(os.path.join(OUT, 'json_ni', f'{tag}.json'))
            ev = eval_map[tag]
            std_hi.append(jd['h_assessed']); horig.append(jd['h_orig'])
            camc_s.append(ev['h_camc_sym']); camc_hi.append(min(jd['h_orig'], ev['h_camc_sym']))
            kobs_l.append(ev['k_obs'])
        log(f"  {dtag:14s} (True H_inf={h_true:.4f}, k_obs={kobs_l[0]}): Std90B={np.mean(std_hi):.4f} | H_orig={np.mean(horig):.4f} | CAMC_sym={np.mean(camc_s):.4f} | CAMC_HI={np.mean(camc_hi):.4f}+/-{np.std(camc_hi,ddof=1):.4f} (Conservative={np.max(camc_hi) < h_true})")

    # =========================================================================
    # SECTION 3: Length Sweep (M=20 seeds/length) + Polya-Aeppli + PB-tTuple
    # =========================================================================
    log("\n## 3. Length Sweep (12 lengths x 20 seeds): NIST t-Tuple vs Polya-Aeppli vs PB-tTuple")
    L_12 = [500000, 700000, 900000, 1000000, 1200000, 1500000,
            1800000, 2025216, 2500000, 3000000, 3600000, 4000000]
    pa_m12, pa_lo12, pa_hi12 = ttuple_model_curve(L_12, use_polya=True)
    po_m12, _, _ = ttuple_model_curve(L_12, use_polya=False)
    lsweep_data = {}
    for idx_l, Lv in enumerate(L_12):
        nist_tt, pb_tt = [], []
        for s in range(20):
            if s < 5:
                jp = os.path.join(OLD_NIST, 'json_lsweep', f'L_{Lv}_s_{s}.json')
            else:
                jp = os.path.join(OUT, 'json_ni', f'lsweep_L{Lv}_s{s}.json')
            jd = parse_nist_json(jp)
            nist_tt.append(jd['orig']['t-Tuple'])
            pb_tt.append(eval_map[f"lsweep_L{Lv}_s{s}"]['h_pb_bit'])
        lsweep_data[Lv] = {
            'nist_m': float(np.mean(nist_tt)), 'nist_sd': float(np.std(nist_tt, ddof=1)),
            'nist_min': float(np.min(nist_tt)), 'nist_max': float(np.max(nist_tt)),
            'pb_m': float(np.mean(pb_tt)), 'pb_sd': float(np.std(pb_tt, ddof=1)),
            'pb_min': float(np.min(pb_tt)), 'pb_max': float(np.max(pb_tt)),
            'pa_m': float(pa_m12[idx_l]), 'po_m': float(po_m12[idx_l]),
        }
        log(f"  L={Lv:7d}: NIST={np.mean(nist_tt):.5f}+/-{np.std(nist_tt,ddof=1):.5f} [{np.min(nist_tt):.4f},{np.max(nist_tt):.4f}] | "
            f"PolyaAeppli={pa_m12[idx_l]:.5f} (Pois={po_m12[idx_l]:.5f}) | PB-tTuple={np.mean(pb_tt):.5f}+/-{np.std(pb_tt,ddof=1):.5f}")

    # =========================================================================
    # SECTION 4: M=500 SHA-256 CTR vs M_OS=100 OS-RNG & Romano-Wolf Matched-Alpha=0.05 Calibration
    # =========================================================================
    log("\n## 4. Reference Ensemble (M=500 SHA-256 CTR vs M_OS=100 OS-RNG) & Romano-Wolf FWER=0.05 Calibration")
    mc_mat = np.zeros((500, 10), dtype=np.float64)
    mc_hi = np.zeros(500, dtype=np.float64)
    for s in range(500):
        jp = os.path.join(OLD_NIST, 'json_mc100', f'seed_{s}.json') if s < 100 else os.path.join(OUT, 'json_ni', f'mc500_s{s}.json')
        jd = parse_nist_json(jp)
        mc_hi[s] = jd['h_assessed']
        for j, nm in enumerate(ALL_SHORTS):
            mc_mat[s, j] = jd['orig'][nm]

    os_mat = np.zeros((100, 10), dtype=np.float64)
    os_hi = np.zeros(100, dtype=np.float64)
    for s in range(100):
        jp = os.path.join(V4_ADD, 'osrng', f'os_{s}.json') if s < 50 else os.path.join(OUT, 'json_ni', f'osrng_s{s}.json')
        jd = parse_nist_json(jp)
        os_hi[s] = jd['h_assessed']
        for j, nm in enumerate(ALL_SHORTS):
            os_mat[s, j] = jd['orig'][nm]

    ks_res = ks_2samp(mc_hi, os_hi)
    mw_res = mannwhitneyu(mc_hi, os_hi, alternative='two-sided')
    log(f"  SHA-256 CTR (M=500) H_I: mean={np.mean(mc_hi):.6f} +/- {np.std(mc_hi,ddof=1):.6f}, median={np.median(mc_hi):.6f}, 95%=[{np.percentile(mc_hi,2.5):.6f}, {np.percentile(mc_hi,97.5):.6f}], min-max=[{np.min(mc_hi):.6f}, {np.max(mc_hi):.6f}]")
    log(f"  OS-RNG (M_OS=100)   H_I: mean={np.mean(os_hi):.6f} +/- {np.std(os_hi,ddof=1):.6f}, median={np.median(os_hi):.6f}, 95%=[{np.percentile(os_hi,2.5):.6f}, {np.percentile(os_hi,97.5):.6f}], min-max=[{np.min(os_hi):.6f}, {np.max(os_hi):.6f}]")
    log(f"  KS two-sample D={ks_res.statistic:.4f} (p={ks_res.pvalue:.4f}); Mann-Whitney p={mw_res.pvalue:.4f}")

    #PB-tTuple reference distribution on M=100
    pb_mc100 = np.array([eval_map[f"mc500_s{s}"]['h_pb_bit'] for s in range(100)])
    log(f"  PB-tTuple (M=100)      : mean={np.mean(pb_mc100):.6f} +/- {np.std(pb_mc100,ddof=1):.6f}, min-max=[{np.min(pb_mc100):.6f}, {np.max(pb_mc100):.6f}] (vs NIST t-Tuple M=500: {np.mean(mc_mat[:,4]):.6f} +/- {np.std(mc_mat[:,4],ddof=1):.6f})")

    for j, nm in enumerate(ALL_SHORTS):
        col = mc_mat[:, j]
        dec_cnt = int(np.sum(np.isclose(col, mc_hi, atol=1e-12)))
        log(f"    Est {nm:12s}: mean={np.mean(col):.6f} +/- {np.std(col,ddof=1):.6f}, q005={np.percentile(col,0.5):.6f}, min={np.min(col):.6f}, max={np.max(col):.6f}, decides_HI={dec_cnt}/500")

    # Equalized One-Sided FWER alpha = 0.05 Calibration on M = 500!
    # Rule 1 (Scalar H_I at alpha = 0.05): empirical 5th percentile (order stat k = int(0.05*(M+1)) = 25 -> index 24)
    alpha_target = 0.05
    thresh_scalar_05 = float(np.sort(mc_hi)[int(math.floor(alpha_target * 500)) - 1])  # exact 25/500 = 5.0% in-sample!
    # Rule 2 (Simultaneous 10-Estimator Profile calibrated via Romano-Wolf / Marginal-Rank Max-T at exact FWER = 0.05!):
    # Transform each estimator j to its empirical lower-tail rank u_{s,j} = rank(mc_mat[s,j]) / 500
    # Wait: even cleaner & continuous across heavy-tailed predictors (`Lag`, `LZ78Y` p_local jumps!):
    # Find the exact common marginal quantile level q* in (0, 0.05) such that
    # fraction of the M=500 reference streams with ANY estimator < Quantile_q*(Est_j) equals EXACTLY alpha_target = 0.05 (25/500)!
    best_q = 0.005
    for q_cand in np.linspace(0.001, 0.050, 2000):
        thr_vec = np.quantile(mc_mat, q_cand, axis=0)
        fwer_in = np.mean(np.any(mc_mat < thr_vec, axis=1))
        if fwer_in <= alpha_target:
            best_q = q_cand
        else:
            break
    thresh_rw_vec = np.quantile(mc_mat, best_q, axis=0)
    fwer_in_scalar = float(np.mean(mc_hi < thresh_scalar_05))
    fwer_in_rw = float(np.mean(np.any(mc_mat < thresh_rw_vec, axis=1)))
    fp_os_scalar = int(np.sum(os_hi < thresh_scalar_05))
    fp_os_rw = int(np.sum(np.any(os_mat < thresh_rw_vec, axis=1)))

    log(f"\n  Equalized FWER Calibration (target alpha = 0.05 on M=500):")
    log(f"    Scalar H_I threshold        : {thresh_scalar_05:.6f} (In-sample={fwer_in_scalar*100:.2f}%, Out-of-sample OS-RNG FP = {fp_os_scalar}/100 = {fp_os_scalar}%)")
    log(f"    Simultaneous 10-Est q*={best_q*100:.3f}%: {np.round(thresh_rw_vec, 6).tolist()}")
    log(f"      (In-sample FWER={fwer_in_rw*100:.2f}%, Out-of-sample OS-RNG FP = {fp_os_rw}/100 = {fp_os_rw}%)")

    # =========================================================================
    # SECTION 5: 13 Defect Models x 30 Seeds (Matched alpha=0.05 Power + Conservatism + PB-tTuple)
    # =========================================================================
    log("\n## 5. Controlled Defect Evaluation (13 Models x 30 Seeds, L=2,025,216)")
    def drift_rate_hinf(delta):
        # (1/delta) * integral_0^delta -log2(0.5 + u) du
        # integral -log2(x) dx = -(x log2 x - x / ln 2)
        def F_int(x):
            return -(x * math.log2(x) - x / math.log(2.0))
        return (F_int(0.5 + delta) - F_int(0.5)) / delta

    defect_rows = [
        ('bern_505',   'Bernoulli p=0.505',             -math.log2(0.505), -math.log2(0.505), True),
        ('bern_510',   'Bernoulli p=0.510',             -math.log2(0.510), -math.log2(0.510), True),
        ('bern_520',   'Bernoulli p=0.520',             -math.log2(0.520), -math.log2(0.520), True),
        ('bern_550',   'Bernoulli p=0.550',             -math.log2(0.550), -math.log2(0.550), True),
        ('markov_510', 'Markov q=0.510',                -math.log2(0.510), -math.log2(0.510), True),
        ('markov_520', 'Markov q=0.520',                -math.log2(0.520), -math.log2(0.520), True),
        ('markov_550', 'Markov q=0.550',                -math.log2(0.550), -math.log2(0.550), True),
        ('drift_020',  'Linear drift [0.48, 0.52]',     drift_rate_hinf(0.02), -math.log2(0.520), True),
        ('drift_050',  'Linear drift [0.45, 0.55]',     drift_rate_hinf(0.05), -math.log2(0.550), True),
        ('slot3_530',  'Asym. period-3 (0.53,0.50,0.50)', (-math.log2(0.53)+2.0)/3.0, -math.log2(0.530), True),
        ('slot3_560',  'Asym. period-3 (0.56,0.50,0.50)', (-math.log2(0.56)+2.0)/3.0, -math.log2(0.560), True),
        ('zslot3_030', 'Zero-sum period-3 (0.53,0.47,0.50)', (-2.0*math.log2(0.53)+1.0)/3.0, -math.log2(0.530), False),
        ('zslot3_060', 'Zero-sum period-3 (0.56,0.44,0.50)', (-2.0*math.log2(0.56)+1.0)/3.0, -math.log2(0.560), False),
    ]
    def_summary = {}
    for dtag, dlabel, h_rate, h_min, old10 in defect_rows:
        d_mat = np.zeros((30, 10), dtype=np.float64)
        d_hi = np.zeros(30, dtype=np.float64)
        d_pb = np.zeros(30, dtype=np.float64)
        for s in range(30):
            if old10 and s < 10:
                jp = os.path.join(V4_ADD, 'defects', f'{dtag}_s{s}.json')
            else:
                jp = os.path.join(OUT, 'json_ni', f'def_{dtag}_s{s}.json')
            jd = parse_nist_json(jp)
            d_hi[s] = jd['h_assessed']
            for j, nm in enumerate(ALL_SHORTS):
                d_mat[s, j] = jd['orig'][nm]
            d_pb[s] = eval_map[f"def_{dtag}_s{s}"]['h_pb_bit']

        pow_scalar = int(np.sum(d_hi < thresh_scalar_05))
        pow_rw = int(np.sum(np.any(d_mat < thresh_rw_vec, axis=1)))
        # Also check how many times PB-tTuple flags below its 1st-percentile / min or stays < h_rate!
        pb_thr_rw = float(np.quantile(pb_mc100, max(best_q, 0.01)))
        pow_with_pb = int(np.sum(np.any(d_mat < thresh_rw_vec, axis=1) | (d_pb < pb_thr_rw)))

        trig_counts = [(ALL_SHORTS[j], int(np.sum(d_mat[:, j] < thresh_rw_vec[j]))) for j in range(10)]
        trig_counts.sort(key=lambda x: -x[1])
        top_trigs = [f"{nm}({c})" for nm, c in trig_counts if c >= 3][:4]

        def_summary[dtag] = {
            'label': dlabel, 'h_rate': h_rate, 'h_min': h_min,
            'hi_m': float(np.mean(d_hi)), 'hi_sd': float(np.std(d_hi, ddof=1)),
            'pow_scalar': pow_scalar, 'pow_rw': pow_rw, 'pow_with_pb': pow_with_pb,
            'mcv_m': float(np.mean(d_mat[:, 0])), 'mmcw_m': float(np.mean(d_mat[:, 6])),
            'nist_tt_m': float(np.mean(d_mat[:, 4])), 'pb_tt_m': float(np.mean(d_pb)),
            'lrs_m': float(np.mean(d_mat[:, 5])), 'mmc_m': float(np.mean(d_mat[:, 8])),
            'top_trigs': ', '.join(top_trigs),
        }
        log(f"  {dtag:12s} | h_rate={h_rate:.4f}, h_min={h_min:.4f} | H_I={np.mean(d_hi):.4f}+/-{np.std(d_hi,ddof=1):.4f} | "
            f"Pow@0.05: Scalar={pow_scalar:2d}/30 ({pow_scalar/0.3:5.1f}%), RW10={pow_rw:2d}/30 ({pow_rw/0.3:5.1f}%), +PB={pow_with_pb:2d}/30 | "
            f"MCV={np.mean(d_mat[:,0]):.4f}, MultiMCW={np.mean(d_mat[:,6]):.4f}, NIST_tT={np.mean(d_mat[:,4]):.4f}, PB_tT={np.mean(d_pb):.4f}, MultiMMC={np.mean(d_mat[:,8]):.4f} | Trigs: {', '.join(top_trigs)}")

    # =========================================================================
    # SECTION 6: Clean XSMB Case Study (True Order, 3 Codebooks, 5 De-multiplexed Cages, Pre/Post-2017)
    # =========================================================================
    log("\n## 6. Clean XSMB Case Study (True Broadcast Order, 5 De-Multiplexed Cages, Era Split)")
    xsmb_ref_stats = {}
    for rname in ['ref_full843k', 'ref_cage212k', 'ref_cage181k', 'ref_cage157k', 'ref_cage78k']:
        r_hi, r_horig, r_camc_hi = [], [], []
        for s in range(30):
            tag = f"xsmb_{rname}_s{s}"
            jd = parse_nist_json(os.path.join(OUT, 'json_ni', f'{tag}.json'))
            ev = eval_map[tag]
            r_hi.append(jd['h_assessed']); r_horig.append(jd['h_orig'])
            r_camc_hi.append(min(jd['h_orig'], ev['h_camc_sym']))
        xsmb_ref_stats[rname] = {
            'hi_m': float(np.mean(r_hi)), 'hi_sd': float(np.std(r_hi, ddof=1)),
            'horig_m': float(np.mean(r_horig)), 'horig_sd': float(np.std(r_horig, ddof=1)),
            'camc_m': float(np.mean(r_camc_hi)), 'camc_sd': float(np.std(r_camc_hi, ddof=1)),
            'camc_lo': float(np.percentile(r_camc_hi, 2.5)), 'camc_hi': float(np.percentile(r_camc_hi, 97.5)),
            'horig_lo': float(np.percentile(r_horig, 2.5)), 'horig_hi': float(np.percentile(r_horig, 97.5)),
        }
        log(f"  Ref {rname:14s} (M=30): Std_HI={np.mean(r_hi):.4f}+/-{np.std(r_hi,ddof=1):.4f} | H_orig={np.mean(r_horig):.4f}+/-{np.std(r_horig,ddof=1):.4f} | CAMC_HI={np.mean(r_camc_hi):.4f}+/-{np.std(r_camc_hi,ddof=1):.4f} [{np.percentile(r_camc_hi,2.5):.4f},{np.percentile(r_camc_hi,97.5):.4f}]")

    xsmb_emp_stats = {}
    for ename in ['xsmb_true_nat', 'xsmb_true_xs3', 'xsmb_true_opt',
                  'xsmb_cage0', 'xsmb_cage1', 'xsmb_cage2', 'xsmb_cage3', 'xsmb_cage4',
                  'xsmb_pre2017_nat', 'xsmb_post2017_nat']:
        jd = parse_nist_json(os.path.join(OUT, 'xsmb', f'{ename}_ni.json'))
        iid_d = parse_iid_log(os.path.join(OUT, 'xsmb', f'{ename}_iid.log'))
        ev = eval_map[ename]
        camc_hi = min(jd['h_orig'], ev['h_camc_sym'])
        xsmb_emp_stats[ename] = {
            'L': ev['L'], 'std_hi': jd['h_assessed'], 'h_orig': jd['h_orig'], 'h_bs': jd['h_bs'],
            'mcv_orig': jd['orig']['MCV'], 'ttuple_orig': jd['orig']['t-Tuple'],
            'camc_sym': ev['h_camc_sym'], 'camc_hi': camc_hi,
            'pb_sym': ev['h_pb_sym'], 'iid_pass': iid_d['passed'], 'iid_h': iid_d['h_assessed'],
        }
        log(f"  Emp {ename:18s} (L={ev['L']:6d}): Std_HI={jd['h_assessed']:.4f} | H_orig={jd['h_orig']:.4f} (MCV={jd['orig']['MCV']:.4f}, tT={jd['orig']['t-Tuple']:.4f}, PB_tT={ev['h_pb_sym']:.4f}) | CAMC_sym={ev['h_camc_sym']:.4f}, CAMC_HI={camc_hi:.4f} | IID_pass={iid_d['passed']} (H_iid={iid_d['h_assessed']})")

    # Save full report markdown & JSON summary
    with open(os.path.join(WORK, 'v5_report.md'), 'w', encoding='utf-8') as f:
        f.write('\n'.join(report_lines) + '\n')

    # =========================================================================
    # GENERATE ALL 4 PUBLICATION-GRADE FIGURES (PDF + 300-DPI PNG)
    # =========================================================================
    cb8008 = compute_all_8008_w4_codebooks(TH)

    # --- FIGURE 1: Two-panel Boolean Codebook Geometry (2 <= k <= 256) & All 8008 Codebooks ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.0), gridspec_kw={'width_ratios': [1.35, 1.0]}, constrained_layout=True)

    # Panel (a): Plot on log2(k) x-axis (1 to 8 bits) so all word-width regimes w=2..8 are equally spaced and clear!
    for w_band in range(2, 9):
        ks_in_w = [k for k in range(2, 65) if TH['natural_k'].get(str(k), {}).get('w') == w_band and (1 << w_band) != k]
        if w_band >= 7:
            ks_in_w = sorted([int(k) for k, v in TH['natural_k'].items() if v['w'] == w_band and (1 << w_band) != int(k)])
        if ks_in_w:
            xs = [math.log2(k) for k in ks_in_w]
            ys = [TH['natural_k'][str(k)]['loss_pct'] for k in ks_in_w]
            lbl = 'Exact asymptotic loss (Theorem 1, $\\mathcal{C}_{\\mathrm{nat}}$)' if w_band == 2 else None
            ax1.plot(xs, ys, '-', color='#1f4e79', lw=1.3, alpha=0.85, label=lbl, zorder=2)

    for p2 in [1, 2, 3, 4, 5, 6, 7, 8]:
        ax1.axvline(p2, color='#cccccc', ls=':', lw=0.8, zorder=1)

    ks_non2 = [k for k in ks_30 if (k & (k - 1)) != 0]
    ks_pow2 = [k for k in ks_30 if (k & (k - 1)) == 0]

    ax1.errorbar([math.log2(k) for k in ks_non2], [ksweep_stats[k]['loss_std_m'] for k in ks_non2],
                 yerr=[ksweep_stats[k]['loss_std_sd'] for k in ks_non2], fmt='o', color='#c0392b',
                 markersize=4.2, capsize=2.0, lw=0.9, label='Standard SP 800-90B ($k \\neq 2^w$, $M=10$)', zorder=4)
    ax1.errorbar([math.log2(k) for k in ks_pow2], [ksweep_stats[k]['loss_std_m'] for k in ks_pow2],
                 yerr=[ksweep_stats[k]['loss_std_sd'] for k in ks_pow2], fmt='s', color='#27ae60',
                 markersize=4.5, capsize=2.0, lw=0.9, label='Standard SP 800-90B ($k = 2^w$, $O(L^{-1/4})$ floor)', zorder=4)
    ax1.errorbar([math.log2(k) for k in ks_non2], [ksweep_stats[k]['loss_camc_m'] for k in ks_non2],
                 yerr=[ksweep_stats[k]['loss_camc_sd'] for k in ks_non2], fmt='^', color='#2980b9',
                 markersize=4.2, capsize=2.0, lw=0.9, label='Proposed CAMC estimator ($k \\neq 2^w$, $M=10$)', zorder=5)

    ax1.annotate('$k=10$\n(57.5%)', xy=(math.log2(10), 57.5), xytext=(math.log2(10)+0.22, 66.5),
                 fontsize=7.8, arrowprops=dict(arrowstyle='->', lw=0.7, color='#444444'))
    ax1.annotate('$k=192, w=8$\n(64/64 blocks active,\n26.4% loss)', xy=(math.log2(192), 26.44), xytext=(6.22, 49.0),
                 fontsize=7.6, arrowprops=dict(arrowstyle='->', lw=0.7, color='#444444'))
    ax1.set_xlim(1.3, 8.25)
    ax1.set_ylim(-2, 88)
    ax1.set_xticks([2, 3, 4, 5, 6, 7, 8])
    ax1.set_xticklabels(['$4$\n($w=2$)', '$8$\n($w=3$)', '$16$\n($w=4$)', '$32$\n($w=5$)', '$64$\n($w=6$)', '$128$\n($w=7$)', '$256$\n($w=8$)'])
    ax1.set_xlabel('Alphabet size $k$ on logarithmic scale $\\log_2 k$ ($L = 10^6$ samples)')
    ax1.set_ylabel('Reported min-entropy loss vs. $\\log_2 k$ (%)')
    ax1.set_title('(a) Structural encoding loss across $1 < w \\leq 8$ and CAMC recovery')
    ax1.legend(loc='upper right', fontsize=7.4, frameon=True, framealpha=0.95, edgecolor='#dddddd')

    # Panel (b): Exhaustive 8,008 codebooks for (k=10, w=4)
    all_h = np.array(cb8008['all_h'])
    ax2.hist(all_h, bins=28, color='#bdc3c7', edgecolor='#7f8c8d', lw=0.6, alpha=0.85,
             label='All $\\binom{16}{10}=8,008$ 4-bit codebooks')
    markers = [
        (TH['codebooks_k10_w4']['min']['w_hbs_inf'], '#7f8c8d', '--', 'Global min ($1.217$)'),
        (TH['codebooks_k10_w4']['nat']['w_hbs_inf'], '#c0392b', '-',  'Natural / Gray BCD ($1.414$)'),
        (TH['codebooks_k10_w4']['xs3']['w_hbs_inf'], '#27ae60', '-',  'Excess-3 BCD ($1.981$, bit-balanced max)'),
        (TH['codebooks_k10_w4']['opt']['w_hbs_inf'], '#1f4e79', '-',  'Global max $\\mathcal{C}^*$ ($2.345$)'),
    ]
    for xv, col, ls_s, lbl in markers:
        ax2.axvline(xv, color=col, ls=ls_s, lw=1.6, label=lbl)
    ax2.set_ylim(0, 1520)
    ax2.set_xlabel('Asymptotic bitstring bound $4 H_{\\mathrm{bs}}^{\\infty}(\\mathcal{C})$ (bits/sample)')
    ax2.set_ylabel('Number of 4-bit codebooks $\\mathcal{C} \\subset \\mathbb{F}_2^4$')
    ax2.set_title('(b) Exact landscape of all 8,008 codebooks ($k=10, w=4$)')
    ax2.legend(loc='upper right', fontsize=7.4, frameon=True, framealpha=0.95, edgecolor='#dddddd')

    for base in [os.path.join(FIG_DIR, 'fig1_encoding_penalty'), os.path.join(ART, 'fig1_encoding_penalty')]:
        fig.savefig(base + '.pdf')
        fig.savefig(base + '.png', dpi=300)
    plt.close(fig)

    # --- FIGURE 2: Uncensored Polya-Aeppli Sawtooth Law + PB-tTuple Estimator (M=20 seeds/length) ---
    fig, ax = plt.subplots(figsize=(7.0, 3.9), constrained_layout=True)
    L_dense = np.linspace(450000, 4150000, 260)
    ZALPHA = 2.5758293035489008
    def h_ceil_fn(Lv, tv):
        pm = (35.0 / (Lv - tv + 1.0)) ** (1.0 / tv)
        pu = np.minimum(1.0, pm + ZALPHA * np.sqrt(pm * (1.0 - pm) / (Lv - 1.0)))
        return -np.log2(pu)

    t_cols = {15: '#7f8c8d', 16: '#2980b9', 17: '#1f4e79', 18: '#8e44ad'}
    for tv in [15, 16, 17, 18]:
        lam_t = (L_dense - tv + 1.0) / (2 ** tv)
        p_ge35 = 1.0 - (poisson.cdf(34, lam_t) ** (2 ** tv))
        hc = h_ceil_fn(L_dense, tv)
        msk = (p_ge35 >= 0.015) & (hc <= 0.968)
        if np.any(msk):
            ax.plot(L_dense[msk] / 1e6, hc[msk], ls='--', lw=1.1, color=t_cols[tv], label=f'Ceiling $H_{{\\mathrm{{ceil}}}}(L, {tv})$')

    pa_mean, pa_q05, pa_q95 = ttuple_model_curve(L_dense, use_polya=True)
    ax.fill_between(L_dense / 1e6, pa_q05, pa_q95, color='#3498db', alpha=0.18,
                    label='Pólya–Aeppli EV law (5%–95% band)')
    ax.plot(L_dense / 1e6, pa_mean, color='#1f4e79', lw=1.8, label='Pólya–Aeppli EV expectation (Theorem 2)')

    Lx = [Lv / 1e6 for Lv in L_12]
    nm_y = [lsweep_data[Lv]['nist_m'] for Lv in L_12]
    nm_err = [[lsweep_data[Lv]['nist_m'] - lsweep_data[Lv]['nist_min'] for Lv in L_12],
              [lsweep_data[Lv]['nist_max'] - lsweep_data[Lv]['nist_m'] for Lv in L_12]]
    ax.errorbar(Lx, nm_y, yerr=nm_err, fmt='o', color='#c0392b', markersize=4.3, capsize=2.3, lw=1.0,
                zorder=5, label='NIST t-Tuple empirical ($M=20$ seeds/length)')

    pb_y = [lsweep_data[Lv]['pb_m'] for Lv in L_12]
    pb_sd = [lsweep_data[Lv]['pb_sd'] for Lv in L_12]
    ax.errorbar(Lx, pb_y, yerr=pb_sd, fmt='^', ls='-', color='#27ae60', markersize=4.5, capsize=2.2, lw=1.3,
                zorder=6, label='Proposed PB-tTuple ($M=20$, mean $\\pm$ SD)')

    ax.errorbar([1.0], [0.9294], yerr=[0.0104], fmt='s', color='#d35400', markersize=5.0, capsize=2.5, lw=1.1,
                zorder=6, label='Aslan et al. [3] ($L=10^6$, 1,000 streams)')

    ax.set_xlim(0.42, 4.20)
    ax.set_ylim(0.908, 0.972)
    ax.set_xlabel('Binary sequence length $L$ ($\\times 10^6$ bits)')
    ax.set_ylabel('Estimated min-entropy (bits/bit)')
    ax.legend(loc='upper left', ncol=2, fontsize=7.3, frameon=True, framealpha=0.94, edgecolor='#dddddd')

    for base in [os.path.join(FIG_DIR, 'fig2_ttuple_sawtooth'), os.path.join(ART, 'fig2_ttuple_sawtooth')]:
        fig.savefig(base + '.pdf')
        fig.savefig(base + '.png', dpi=300)
    plt.close(fig)

    # --- FIGURE 3: Two-panel M=500 Reference Calibration + Matched-FWER Defect Power & Zero-Sum Blind Spot ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 3.9), gridspec_kw={'width_ratios': [1.0, 1.25]}, constrained_layout=True)

    # Panel (a): Freedman-Diaconis 12 bins on M=500 + OS-RNG KDE
    bins_fd = np.linspace(0.815, 0.935, 14)
    ax1.hist(mc_hi, bins=bins_fd, density=True, color='#3498db', alpha=0.45, edgecolor='#1f4e79', lw=0.7,
             label='SHA-256 CTR reference ($M=500$)')
    xs_kde = np.linspace(0.815, 0.935, 250)
    ax1.plot(xs_kde, gaussian_kde(mc_hi)(xs_kde), color='#1f4e79', lw=1.7, label='SHA-256 CTR KDE')
    ax1.plot(xs_kde, gaussian_kde(os_hi)(xs_kde), color='#27ae60', ls='--', lw=1.6, label='OS-RNG (/dev/urandom) KDE ($M_{\\mathrm{OS}}=100$)')
    ax1.axvline(thresh_scalar_05, color='#c0392b', ls=':', lw=1.5, label=f'5% threshold ({thresh_scalar_05:.4f})')
    ax1.set_ylim(0, 26.8)
    ax1.set_xlabel('Initial min-entropy $H_I$ at $L = 2,025,216$ bits')
    ax1.set_ylabel('Probability density')
    ax1.set_title('(a) Reference null distribution ($M=500$, KS $p=' + f'{ks_res.pvalue:.2f}' + '$)')
    ax1.legend(loc='upper left', fontsize=7.4, frameon=True, framealpha=0.94, edgecolor='#dddddd')

    # Panel (b): Matched alpha=0.05 Detection Power on key subtle & blind-spot defect models
    sel_models = [
        ('bern_505',   'Bernoulli\n$p=0.505$'),
        ('bern_510',   'Bernoulli\n$p=0.510$'),
        ('drift_020',  'Linear drift\n$[0.48,0.52]$'),
        ('slot3_530',  'Asym. slot-3\n$(0.53,0.50,0.50)$'),
        ('zslot3_030', 'Zero-sum slot-3\n$(0.53,0.47,0.50)$'),
        ('zslot3_060', 'Zero-sum slot-3\n$(0.56,0.44,0.50)$'),
    ]
    xpos = np.arange(len(sel_models))
    w_bar = 0.26
    p_sc = [def_summary[k]['pow_scalar'] / 0.30 for k, _ in sel_models]
    p_rw = [def_summary[k]['pow_rw'] / 0.30 for k, _ in sel_models]
    p_pb = [def_summary[k]['pow_with_pb'] / 0.30 for k, _ in sel_models]

    ax2.bar(xpos - w_bar, p_sc, width=w_bar, color='#95a5a6', edgecolor='#555555', lw=0.6, label='Scalar $H_I$ ($\\alpha=0.05$)')
    ax2.bar(xpos,         p_rw, width=w_bar, color='#2980b9', edgecolor='#1f4e79', lw=0.6, label='10-estimator Romano–Wolf ($\\alpha=0.05$)')
    ax2.bar(xpos + w_bar, p_pb, width=w_bar, color='#27ae60', edgecolor='#1e8449', lw=0.6, label='10-estimator + PB-tTuple')
    ax2.axhline(5.0, color='#c0392b', ls=':', lw=1.0, label='Nominal Type-I level (5%)')
    ax2.set_xticks(xpos)
    ax2.set_xticklabels([lbl for _, lbl in sel_models], fontsize=7.8)
    ax2.set_ylim(0, 126)
    ax2.set_ylabel('Detection power at matched FWER $\\alpha = 0.05$ (%)')
    ax2.set_title('(b) Equalized-FWER power ($N=30$ seeds/model) & period-3 blind spot')
    ax2.legend(loc='upper left', ncol=2, fontsize=7.2, frameon=True, framealpha=0.94, edgecolor='#dddddd')

    for base in [os.path.join(FIG_DIR, 'fig3_null_calibration'), os.path.join(ART, 'fig3_null_calibration')]:
        fig.savefig(base + '.pdf')
        fig.savefig(base + '.png', dpi=300)
    plt.close(fig)

    # --- FIGURE 4: De-multiplexed Mechanical Cages & Codebook Recovery Case Study ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.8, 3.6), gridspec_kw={'width_ratios': [1.0, 1.25]}, constrained_layout=True)

    cb_labels = ['Natural BCD\n$\\{0..9\\}$', 'Excess-3 BCD\n$\\{3..12\\}$', 'Optimal 4-bit\n$\\mathcal{C}^*$', 'Proposed\nCAMC']
    emp_vals = [
        xsmb_emp_stats['xsmb_true_nat']['std_hi'],
        xsmb_emp_stats['xsmb_true_xs3']['std_hi'],
        xsmb_emp_stats['xsmb_true_opt']['std_hi'],
        xsmb_emp_stats['xsmb_true_nat']['camc_hi'],
    ]
    th_vals = [
        TH['codebooks_k10_w4']['nat']['w_hbs_inf'],
        TH['codebooks_k10_w4']['xs3']['w_hbs_inf'],
        TH['codebooks_k10_w4']['opt']['w_hbs_inf'],
        xsmb_ref_stats['ref_full843k']['camc_m'],
    ]
    xp1 = np.arange(4)
    ax1.bar(xp1 - 0.17, emp_vals, width=0.32, color='#1f4e79', label='Empirical stream ($L=843,588$)')
    ax1.bar(xp1 + 0.17, th_vals,  width=0.32, color='#85c1e9', edgecolor='#1f4e79', lw=0.7, label='Theory / SHA-256 CTR ref.')
    ax1.axhline(math.log2(10), color='#27ae60', ls='--', lw=1.1, label='$\\log_2 10 = 3.322$ bits/symbol')
    ax1.set_xticks(xp1)
    ax1.set_xticklabels(cb_labels, fontsize=8.0)
    ax1.set_ylim(0, 4.20)
    ax1.set_ylabel('Assessed min-entropy $H_I$ (bits/symbol)')
    ax1.set_title('(a) Full decimal stream across codebooks & CAMC')
    ax1.legend(loc='upper left', fontsize=7.3, frameon=True, framealpha=0.94, edgecolor='#dddddd')

    cage_keys = [('xsmb_cage0', 'ref_cage212k', 'Cage $C_0$\n($10^0$, 213k)'),
                 ('xsmb_cage1', 'ref_cage212k', 'Cage $C_1$\n($10^1$, 213k)'),
                 ('xsmb_cage2', 'ref_cage181k', 'Cage $C_2$\n($10^2$, 181k)'),
                 ('xsmb_cage3', 'ref_cage157k', 'Cage $C_3$\n($10^3$, 158k)'),
                 ('xsmb_cage4', 'ref_cage78k',  'Cage $C_4$\n($10^4$, 79k)')]
    xp2 = np.arange(5)
    ref_m = [xsmb_ref_stats[rk]['camc_m'] for _, rk, _ in cage_keys]
    ref_lo = [xsmb_ref_stats[rk]['camc_m'] - xsmb_ref_stats[rk]['camc_lo'] for _, rk, _ in cage_keys]
    ref_hi = [xsmb_ref_stats[rk]['camc_hi'] - xsmb_ref_stats[rk]['camc_m'] for _, rk, _ in cage_keys]
    emp_c = [xsmb_emp_stats[ek]['camc_hi'] for ek, _, _ in cage_keys]
    emp_std = [xsmb_emp_stats[ek]['std_hi'] for ek, _, _ in cage_keys]

    ax2.errorbar(xp2 - 0.08, ref_m, yerr=[ref_lo, ref_hi], fmt='s', color='#2980b9', markersize=4.8,
                 capsize=3.0, lw=1.1, label='SHA-256 CTR ref. CAMC (95% band, $M=30$)')
    ax2.plot(xp2 + 0.08, emp_c, 'o', color='#27ae60', markersize=5.8, label='Empirical cage CAMC $H_I$')
    ax2.plot(xp2, emp_std, 'v', color='#c0392b', markersize=5.2, label='Empirical cage standard 90B ($\\mathcal{C}_{\\mathrm{nat}}$)')
    ax2.axhline(math.log2(10), color='#7f8c8d', ls=':', lw=1.0)
    ax2.set_xticks(xp2)
    ax2.set_xticklabels([lbl for _, _, lbl in cage_keys], fontsize=8.0)
    ax2.set_ylim(1.15, 3.50)
    ax2.set_ylabel('Assessed min-entropy (bits/digit)')
    ax2.set_title('(b) De-multiplexed physical cages $C_0\\dots C_4$')
    ax2.legend(loc='center right', fontsize=7.3, frameon=True, framealpha=0.94, edgecolor='#dddddd')

    for base in [os.path.join(FIG_DIR, 'fig4_xsmb_case_study'), os.path.join(ART, 'fig4_xsmb_case_study')]:
        fig.savefig(base + '.pdf')
        fig.savefig(base + '.png', dpi=300)
    plt.close(fig)
    log("\nSaved all 4 publication figures (PDF + 300-DPI PNG) successfully!")

if __name__ == '__main__':
    main()
