# -*- coding: utf-8 -*-
"""Complete V7 Mathematical, Statistical & Experimental Audit + 4-Figure Suite for JCEN."""
import csv
import json
import math
import os
import numpy as np
from scipy.stats import ks_2samp, mannwhitneyu, poisson, gaussian_kde, beta

WORK = os.environ.get('NIST90B_WORK', '.')
ART = os.environ.get('NIST90B_OUT', '.')
OLD_NIST = os.path.join(os.environ.get('NIST90B_ROOT', '.'), 'reports\\90b_v3_nist')
V4_ADD = r'.\scratch\v3_work\v4_addendum'
OUT = os.path.join(WORK, 'out')
FIG_DIR = os.path.join(WORK, 'figures')
os.environ['MPLCONFIGDIR'] = os.path.join(WORK, 'mpl_cache')
os.makedirs(FIG_DIR, exist_ok=True)

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams.update({
    'font.family': 'serif',
    'font.serif': ['Times New Roman', 'DejaVu Serif'],
    'mathtext.fontset': 'stix',
    'font.size': 9.5,
    'axes.labelsize': 10.0,
    'axes.titlesize': 10.0,
    'xtick.labelsize': 8.4,
    'ytick.labelsize': 8.8,
    'legend.fontsize': 7.5,
    'axes.linewidth': 0.8,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
})

from analyze_and_plot_v5 import parse_nist_json, ALL_SHORTS, compute_all_8008_w4_codebooks, polya_aeppli_cdf
from test_joint_ttuple_v6 import joint_ttuple_curve

def clopper_pearson_ci(k, n, alpha=0.05):
    lo = 0.0 if k == 0 else float(beta.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return lo, hi

def load_eval_csv(path):
    mp = {}
    with open(path, 'r', encoding='utf-8') as f:
        for row in csv.DictReader(f):
            mp[row['tag']] = {
                k: (float(v) if k not in ('tag', 'L', 'w', 'k_decl', 'k_obs', 't_pb_sym', 't_pb_bit') else (int(v) if k != 'tag' else v))
                for k, v in row.items()
            }
    return mp

def mu_periodic(pvec):
    P = len(pvec)
    q = np.zeros((P, 64))
    for r in range(P):
        ps = [pvec[(6 * r + j) % P] for j in range(6)]
        for b in range(64):
            pr = 1.0
            for j in range(6):
                pr *= ps[j] if ((b >> (5 - j)) & 1) else (1.0 - ps[j])
            q[r, b] = pr
    q_sup = np.prod(1.0 - q, axis=0)
    m = np.arange(1, 3500, dtype=np.float64)
    mu = 0.0
    for r in range(P):
        for b in range(64):
            p_no = 1.0
            for d in range(1, r + 1):
                if d > 1:
                    mu += (1.0 / P) * q[r, b] * p_no * q[r - d, b] * math.log2(d)
                p_no *= (1.0 - q[r - d, b])
            p_esc = q[r, b] * p_no
            for j in range(P):
                rj = q[j, b] * float(np.prod([1.0 - q[u, b] for u in range(j + 1, P)]))
                mu += (1.0 / P) * p_esc * rj * float(np.sum((q_sup[b] ** (m - 1.0)) * np.log2(m * P + r - j)))
    return mu

def main():
    with open(os.path.join(WORK, 'v5_theory.json'), 'r', encoding='utf-8') as f:
        TH = json.load(f)
    with open(os.path.join(WORK, 'corollary1_424_certificate.json'), 'r', encoding='utf-8') as f:
        CERT = json.load(f)

    ev5 = load_eval_csv(os.path.join(OUT, 'all_v5_eval.csv'))
    ev6 = load_eval_csv(os.path.join(OUT, 'all_v6_eval.csv'))
    ev7 = load_eval_csv(os.path.join(OUT, 'all_v7_eval.csv'))
    ev = {**ev5, **ev6, **ev7}

    pb_mc500_map = {}
    with open(os.path.join(OUT, 'v6_mc500_pb.csv'), 'r', encoding='utf-8') as f:
        for row in csv.DictReader(f):
            idx = int(row['tag'].split('_s')[1])
            pb_mc500_map[idx] = (float(row['h_pb_bit']), int(row['t_pb_bit']))

    lines = ["# V7 Complete Mathematical, Statistical & Experimental Audit Report\n"]
    def log(s=""):
        print(s)
        lines.append(s)

    # =========================================================================
    # 0. Corollary 1.1 Interval Certificate & Proposition 1 Boundary Check
    # =========================================================================
    log("## 0. Corollary 1.1 Rigorous 424-Pair Interval Certificate & Proposition 1 Boundary Check")
    log(f"  Certified pairs: {CERT['total_certified_pairs']}/424 | all_disjoint={CERT['all_intervals_strictly_disjoint']} | "
        f"min_gap={CERT['minimum_separation_gap_across_all_424']:.8e} at (w={CERT['minimum_gap_pair']['w']}, k={CERT['minimum_gap_pair']['k']})")

    ks_30 = [3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 16, 17, 24, 31, 32,
             33, 37, 48, 63, 64, 65, 96, 127, 128, 129, 160, 192, 240, 255, 256]
    ksweep_stats = {}
    for k in ks_30:
        ni_hass, camc_hi = [], []
        w = TH['natural_k'][str(k)]['w']
        for s in range(10):
            tag = f"ksweep_k{k}_s{s}"
            jd = parse_nist_json(os.path.join(OUT, 'json_ni', f'{tag}.json'))
            ni_hass.append(jd['h_assessed'])
            camc_hi.append(min(jd['h_orig'], ev[tag]['h_camc_sym']))
        cap = math.log2(k)
        ksweep_stats[k] = {
            'w': w, 'cap': cap,
            'loss_std_m': (1.0 - float(np.mean(ni_hass)) / cap) * 100.0,
            'loss_std_sd': (float(np.std(ni_hass, ddof=1)) / cap) * 100.0,
            'loss_camc_m': (1.0 - float(np.mean(camc_hi)) / cap) * 100.0,
            'loss_camc_sd': (float(np.std(camc_hi, ddof=1)) / cap) * 100.0,
        }

    # =========================================================================
    # 1. t-Tuple Terminal-Order & Polya-Aeppli vs Poisson Clustering Audit (1,600 streams)
    # =========================================================================
    log("\n## 1. t-Tuple Terminal-Order Audit & Polya-Aeppli vs Poisson Clustering Metrics (1,600 IID streams)")
    L_12 = [500000, 700000, 900000, 1000000, 1200000, 1500000,
            1800000, 2025216, 2500000, 3000000, 3600000, 4000000]
    jpa_m12, jpa_sd12, jpa_lo12, jpa_hi12, jpa_stops = joint_ttuple_curve(L_12, use_polya=True, exact_clump_01=True)
    jpo_m12, jpo_sd12, jpo_lo12, jpo_hi12, jpo_stops = joint_ttuple_curve(L_12, use_polya=False)

    aud_by_L = {Lv: [] for Lv in L_12}
    with open(os.path.join(OUT, 'v7_ttuple_terminal_audit.csv'), 'r', encoding='utf-8') as f:
        for row in csv.DictReader(f):
            Lv = int(row['L'])
            aud_by_L[Lv].append({
                't_stop': int(row['t_stop']), 'c_term': int(row['c_term']),
                'argmax_i': int(row['argmax_i']),
                'h_exact': float(row['h_exact']), 'h_term': float(row['h_term']),
                'c0': int(row['c_0pow17']), 'cnp': int(row['c_0pow16_1']),
            })

    tot_streams = sum(len(v) for v in aud_by_L.values())
    tot_term_eq = sum(sum(1 for r in v if r['argmax_i'] == r['t_stop']) for v in aud_by_L.values())
    max_term_diff = max(max(abs(r['h_exact'] - r['h_term']) for r in v) for v in aud_by_L.values())
    log(f"  Terminal-order exact match across ALL {tot_streams} IID streams: {tot_term_eq}/{tot_streams} ({100.0*tot_term_eq/tot_streams:.2f}%), max |h_exact - h_term| = {max_term_diff:.8e}")

    emp100_m, cov_pa, cov_po = [], [], []
    tvd_stop_pa, tvd_stop_po = [], []
    for idx_l, Lv in enumerate(L_12):
        rows = aud_by_L[Lv]
        N_cur = len(rows)
        he = np.array([r['h_exact'] for r in rows])
        ts = np.array([r['t_stop'] for r in rows])
        emp100_m.append(float(np.mean(he)))
        in_pa = float(np.mean((he >= jpa_lo12[idx_l]) & (he <= jpa_hi12[idx_l])))
        in_po = float(np.mean((he >= jpo_lo12[idx_l]) & (he <= jpo_hi12[idx_l])))
        cov_pa.append(in_pa); cov_po.append(in_po)

        pa_st = jpa_stops[idx_l][1]
        po_st = jpo_stops[idx_l][1]
        all_t = sorted(set(ts.tolist()) | set(pa_st.keys()) | set(po_st.keys()))
        emp_st = {t: float(np.mean(ts == t)) for t in all_t}
        tv_pa = 0.5 * sum(abs(emp_st.get(t, 0.0) - pa_st.get(t, 0.0)) for t in all_t)
        tv_po = 0.5 * sum(abs(emp_st.get(t, 0.0) - po_st.get(t, 0.0)) for t in all_t)
        tvd_stop_pa.append(tv_pa); tvd_stop_po.append(tv_po)

        extra_17 = ""
        if Lv >= 1500000:
            p_c0_ge35  = int(sum(1 for r in rows if r['c0'] >= 35))
            p_cnp_ge35 = int(sum(1 for r in rows if r['cnp'] >= 35))
            lam17 = (Lv - 16.0) / (2 ** 17)
            th_pa_0 = 1.0 - float(polya_aeppli_cdf(34, 0.5 * lam17, 0.5)[34])
            th_po_0 = 1.0 - float(poisson.cdf(34, lam17))
            extra_17 = f" | P(0^17>=35): emp={p_c0_ge35}/{N_cur} ({100*p_c0_ge35/N_cur:.1f}%), PA={100*th_pa_0:.2f}%, Pois={100*th_po_0:.3f}% | P(0^16 1>=35): emp={p_cnp_ge35}/{N_cur}"

        log(f"  L={Lv:7d} (N={N_cur:3d}): Emp={np.mean(he):.5f}+/-{np.std(he,ddof=1):.5f} | "
            f"Stops emp={ {t: round(emp_st[t],3) for t in all_t if emp_st[t]>0} } vs PA={pa_st} vs Pois={po_st} | "
            f"90%-cov PA={100*in_pa:.1f}% Pois={100*in_po:.1f}%{extra_17}")

    log(f"  Across 12 lengths (N=100/500): Mean |Emp - JointPA| = {np.mean(np.abs(np.array(emp100_m) - jpa_m12)):.6f} vs JointPois = {np.mean(np.abs(np.array(emp100_m) - jpo_m12)):.6f}")
    log(f"  Stopping-order TVD mean: JointPA = {np.mean(tvd_stop_pa):.4f} vs JointPois = {np.mean(tvd_stop_po):.4f} | Mean 90% coverage: PA = {100*np.mean(cov_pa):.2f}% vs Pois = {100*np.mean(cov_po):.2f}%")

    # Keep M=20 lsweep_data for Table 3 / Figure 2 consistency
    lsweep_data = {}
    for idx_l, Lv in enumerate(L_12):
        nist_tt, pb_tt, pb_ts = [], [], []
        for s in range(20):
            jp = os.path.join(OLD_NIST, 'json_lsweep', f'L_{Lv}_s_{s}.json') if s < 5 else os.path.join(OUT, 'json_ni', f'lsweep_L{Lv}_s{s}.json')
            nist_tt.append(parse_nist_json(jp)['orig']['t-Tuple'])
            pb_tt.append(ev[f"lsweep_L{Lv}_s{s}"]['h_pb_bit'])
            pb_ts.append(ev[f"lsweep_L{Lv}_s{s}"]['t_pb_bit'])
        lsweep_data[Lv] = {
            'nist_m': float(np.mean(nist_tt)), 'nist_sd': float(np.std(nist_tt, ddof=1)),
            'nist_min': float(np.min(nist_tt)), 'nist_max': float(np.max(nist_tt)),
            'pb_m': float(np.mean(pb_tt)), 'pb_sd': float(np.std(pb_tt, ddof=1)),
            'pb_ts': sorted(set(pb_ts)),
            'jpa_m': float(jpa_m12[idx_l]), 'jpa_sd': float(jpa_sd12[idx_l]),
            'jpo_m': float(jpo_m12[idx_l]),
        }

    # =========================================================================
    # 2. Clean-Split FWER Calibration with Permanently Archived OS-RNG (osrng7)
    # =========================================================================
    log("\n## 2. Clean-Split Joint Calibration (M_cal=500 -> M_hold=500 + Archived M_OS=100 osrng100_packed.bin)")
    with open(os.path.join(OUT, 'osrng100_sha256.txt'), 'r', encoding='utf-8') as f:
        os_sha = f.read().strip().split()[0]
    log(f"  Archived osrng100_packed.bin SHA-256: {os_sha}")

    cal_mat10 = np.zeros((500, 10), dtype=np.float64)
    cal_hi    = np.zeros(500, dtype=np.float64)
    cal_pb    = np.zeros(500, dtype=np.float64)
    for s in range(500):
        jp = os.path.join(OLD_NIST, 'json_mc100', f'seed_{s}.json') if s < 100 else os.path.join(OUT, 'json_ni', f'mc500_s{s}.json')
        jd = parse_nist_json(jp)
        cal_hi[s] = jd['h_assessed']
        for j, nm in enumerate(ALL_SHORTS):
            cal_mat10[s, j] = jd['orig'][nm]
        cal_pb[s] = pb_mc500_map[s][0]
    cal_mat11 = np.column_stack([cal_mat10, cal_pb])

    hold_mat10 = np.zeros((500, 10), dtype=np.float64)
    hold_hi    = np.zeros(500, dtype=np.float64)
    hold_pb    = np.zeros(500, dtype=np.float64)
    for idx_h, s in enumerate(range(1000, 1500)):
        tag = f"holdout_s{s:04d}"
        jd = parse_nist_json(os.path.join(OUT, 'v6_json_ni', f'{tag}.json'))
        hold_hi[idx_h] = jd['h_assessed']
        for j, nm in enumerate(ALL_SHORTS):
            hold_mat10[idx_h, j] = jd['orig'][nm]
        hold_pb[idx_h] = ev[tag]['h_pb_bit']
    hold_mat11 = np.column_stack([hold_mat10, hold_pb])

    os7_mat10 = np.zeros((100, 10), dtype=np.float64)
    os7_hi    = np.zeros(100, dtype=np.float64)
    os7_pb    = np.zeros(100, dtype=np.float64)
    for s in range(100):
        tag = f"osrng7_s{s:03d}"
        jd = parse_nist_json(os.path.join(OUT, 'v7_json_ni', f'{tag}.json'))
        os7_hi[s] = jd['h_assessed']
        for j, nm in enumerate(ALL_SHORTS):
            os7_mat10[s, j] = jd['orig'][nm]
        os7_pb[s] = ev[tag]['h_pb_bit']
    os7_mat11 = np.column_stack([os7_mat10, os7_pb])

    # Proposition 1 boundary point-mass check: how many streams hit Compression == 1.0?
    n_comp1_cal  = int(np.sum(cal_mat10[:, 3] >= 0.9999999))
    n_comp1_hold = int(np.sum(hold_mat10[:, 3] >= 0.9999999))
    log(f"  Proposition 1 boundary point-mass check (Compression == 1.0): M_cal={n_comp1_cal}/500 ({100*n_comp1_cal/500:.2f}%), M_hold={n_comp1_hold}/500 ({100*n_comp1_hold/500:.2f}%)")

    ks_hold = ks_2samp(cal_hi, hold_hi)
    ks_os7  = ks_2samp(cal_hi, os7_hi)
    mw_os7  = mannwhitneyu(cal_hi, os7_hi, alternative='two-sided')

    log(f"  M_cal=500  SHA-256 CTR H_I: {np.mean(cal_hi):.6f} +/- {np.std(cal_hi,ddof=1):.6f}, 95%=[{np.percentile(cal_hi,2.5):.6f}, {np.percentile(cal_hi,97.5):.6f}]")
    log(f"  M_hold=500 SHA-256 CTR H_I: {np.mean(hold_hi):.6f} +/- {np.std(hold_hi,ddof=1):.6f}, 95%=[{np.percentile(hold_hi,2.5):.6f}, {np.percentile(hold_hi,97.5):.6f}] (KS D={ks_hold.statistic:.4f}, p={ks_hold.pvalue:.4f})")
    log(f"  M_OS=100   Archived OS-RNG H_I: {np.mean(os7_hi):.6f} +/- {np.std(os7_hi,ddof=1):.6f}, min-max=[{np.min(os7_hi):.6f}, {np.max(os7_hi):.6f}], 95%=[{np.percentile(os7_hi,2.5):.6f}, {np.percentile(os7_hi,97.5):.6f}] (KS D={ks_os7.statistic:.4f}, p={ks_os7.pvalue:.4f}; MW p={mw_os7.pvalue:.4f})")
    log(f"  PB-tTuple on Archived M_OS=100: {np.mean(os7_pb):.6f} +/- {np.std(os7_pb,ddof=1):.6f} [{np.min(os7_pb):.6f}, {np.max(os7_pb):.6f}]")

    alpha_target = 0.05
    thr_scalar = float(np.sort(cal_hi)[int(math.floor(alpha_target * 500)) - 1])

    q10_best = 0.001
    for qc in np.linspace(0.001, 0.050, 4901):
        tv = np.quantile(cal_mat10, qc, axis=0)
        if np.mean(np.any(cal_mat10 < tv, axis=1)) <= alpha_target:
            q10_best = float(qc)
        else:
            break
    thr_vec10 = np.quantile(cal_mat10, q10_best, axis=0)

    q11_best = 0.001
    for qc in np.linspace(0.001, 0.050, 4901):
        tv = np.quantile(cal_mat11, qc, axis=0)
        if np.mean(np.any(cal_mat11 < tv, axis=1)) <= alpha_target:
            q11_best = float(qc)
        else:
            break
    thr_vec11 = np.quantile(cal_mat11, q11_best, axis=0)

    for rlbl, cal_fl, hold_fl, os_fl in [
        ("Rule 1: Scalar H_I", cal_hi < thr_scalar, hold_hi < thr_scalar, os7_hi < thr_scalar),
        (f"Rule 2: 10-Est Common-Quantile (q10*={q10_best*100:.3f}%)",
         np.any(cal_mat10 < thr_vec10, axis=1), np.any(hold_mat10 < thr_vec10, axis=1), np.any(os7_mat10 < thr_vec10, axis=1)),
        (f"Rule 3: Joint 11-Est Common-Quantile (q11*={q11_best*100:.3f}%)",
         np.any(cal_mat11 < thr_vec11, axis=1), np.any(hold_mat11 < thr_vec11, axis=1), np.any(os7_mat11 < thr_vec11, axis=1)),
    ]:
        kc, kh, ko = int(np.sum(cal_fl)), int(np.sum(hold_fl)), int(np.sum(os_fl))
        h_lo, h_hi = clopper_pearson_ci(kh, 500)
        o_lo, o_hi = clopper_pearson_ci(ko, 100)
        log(f"  {rlbl}: In-sample={kc}/500 ({kc/5.0:.2f}%) | Holdout={kh}/500 ({kh/5.0:.2f}%, CP [{h_lo*100:.2f}%, {h_hi*100:.2f}%]) | Archived OS-RNG={ko}/100 ({ko:.1f}%, CP [{o_lo*100:.2f}%, {o_hi*100:.2f}%])")

    # =========================================================================
    # 3. Complete Defect & Stationary Random-Phase Periodic Suite (27 binary models!)
    # =========================================================================
    log("\n## 3. Binary Defect Suite + Negative-Delta_mu & Strictly Stationary Random-Phase Periodic Models (N=30, L=2,025,216)")
    F0 = mu_periodic([0.5])
    def drift_rate_hinf(delta):
        def F_int(x): return -(x * math.log2(x) - x / math.log(2.0))
        return (F_int(0.5 + delta) - F_int(0.5)) / delta

    defect_rows = [
        ('bern_505',      'Bernoulli p=0.505',                       -math.log2(0.505), -math.log2(0.505), 'v5_old10', None),
        ('bern_510',      'Bernoulli p=0.510',                       -math.log2(0.510), -math.log2(0.510), 'v5_old10', None),
        ('bern_520',      'Bernoulli p=0.520',                       -math.log2(0.520), -math.log2(0.520), 'v5_old10', None),
        ('bern_550',      'Bernoulli p=0.550',                       -math.log2(0.550), -math.log2(0.550), 'v5_old10', None),
        ('markov_510',    'Markov q=0.510',                          -math.log2(0.510), -math.log2(0.510), 'v5_old10', None),
        ('markov_520',    'Markov q=0.520',                          -math.log2(0.520), -math.log2(0.520), 'v5_old10', None),
        ('markov_550',    'Markov q=0.550',                          -math.log2(0.550), -math.log2(0.550), 'v5_old10', None),
        ('drift_020',     'Linear drift [0.48, 0.52]',               drift_rate_hinf(0.02), -math.log2(0.520), 'v5_old10', None),
        ('drift_050',     'Linear drift [0.45, 0.55]',               drift_rate_hinf(0.05), -math.log2(0.550), 'v5_old10', None),
        ('slot3_530',     'Asym. P=3 (0.53,0.50,0.50)',              (-math.log2(0.53)+2.0)/3.0, -math.log2(0.530), 'v5_old10', [0.53,0.50,0.50]),
        ('slot3_560',     'Asym. P=3 (0.56,0.50,0.50)',              (-math.log2(0.56)+2.0)/3.0, -math.log2(0.560), 'v5_old10', [0.56,0.50,0.50]),
        ('zslot3_030',    'Zero-sum P=3 (0.53,0.47,0.50)',           (-2.0*math.log2(0.53)+1.0)/3.0, -math.log2(0.530), 'v5_all', [0.53,0.47,0.50]),
        ('zslot3_060',    'Zero-sum P=3 (0.56,0.44,0.50)',           (-2.0*math.log2(0.56)+1.0)/3.0, -math.log2(0.560), 'v5_all', [0.56,0.44,0.50]),
        # Fixed-phase coprime P in {5, 7} (4 with Delta_mu > 0, 3 with Delta_mu < 0!)
        ('p5_1p15',       'Fixed P=5 (0.65,0.35,0.5^3)',             (-2.0*math.log2(0.65)+3.0)/5.0, -math.log2(0.650), 'v6', [0.65,0.35,0.50,0.50,0.50]),
        ('p5_2p10',       'Fixed P=5 (0.60,0.40)^2,0.5',             (-4.0*math.log2(0.60)+1.0)/5.0, -math.log2(0.600), 'v6', [0.60,0.40,0.60,0.40,0.50]),
        ('p5_2p15',       'Fixed P=5 (0.65,0.35)^2,0.5 [dMu<0]',     (-4.0*math.log2(0.65)+1.0)/5.0, -math.log2(0.650), 'v7', [0.65,0.35,0.65,0.35,0.50]),
        ('p7_1p18',       'Fixed P=7 (0.68,0.32,0.5^5)',             (-2.0*math.log2(0.68)+5.0)/7.0, -math.log2(0.680), 'v6', [0.68,0.32,0.50,0.50,0.50,0.50,0.50]),
        ('p7_3p10',       'Fixed P=7 (0.60,0.40)^3,0.5',             (-6.0*math.log2(0.60)+1.0)/7.0, -math.log2(0.600), 'v6', [0.60,0.40,0.60,0.40,0.60,0.40,0.50]),
        ('p7_3p15',       'Fixed P=7 (0.65,0.35)^3,0.5 [dMu<0]',     (-6.0*math.log2(0.65)+1.0)/7.0, -math.log2(0.650), 'v7', [0.65,0.35,0.65,0.35,0.65,0.35,0.50]),
        ('p7_3c10',       'Fixed P=7 (0.6^3,0.4^3,0.5) [dMu<0]',     (-6.0*math.log2(0.60)+1.0)/7.0, -math.log2(0.600), 'v7', [0.60,0.60,0.60,0.40,0.40,0.40,0.50]),
        # Strictly stationary random-phase U ~ Uniform{0..P-1}!
        ('stat_p5_1p15',  'Stat. P=5 (0.65,0.35,0.5^3)',             (-2.0*math.log2(0.65)+3.0)/5.0, -math.log2(0.650), 'v7', [0.65,0.35,0.50,0.50,0.50]),
        ('stat_p5_2p10',  'Stat. P=5 (0.60,0.40)^2,0.5',             (-4.0*math.log2(0.60)+1.0)/5.0, -math.log2(0.600), 'v7', [0.60,0.40,0.60,0.40,0.50]),
        ('stat_p5_2p15',  'Stat. P=5 (0.65,0.35)^2,0.5 [dMu<0]',     (-4.0*math.log2(0.65)+1.0)/5.0, -math.log2(0.650), 'v7', [0.65,0.35,0.65,0.35,0.50]),
        ('stat_p7_1p18',  'Stat. P=7 (0.68,0.32,0.5^5)',             (-2.0*math.log2(0.68)+5.0)/7.0, -math.log2(0.680), 'v7', [0.68,0.32,0.50,0.50,0.50,0.50,0.50]),
        ('stat_p7_3p10',  'Stat. P=7 (0.60,0.40)^3,0.5',             (-6.0*math.log2(0.60)+1.0)/7.0, -math.log2(0.600), 'v7', [0.60,0.40,0.60,0.40,0.60,0.40,0.50]),
        ('stat_p7_3p15',  'Stat. P=7 (0.65,0.35)^3,0.5 [dMu<0]',     (-6.0*math.log2(0.65)+1.0)/7.0, -math.log2(0.650), 'v7', [0.65,0.35,0.65,0.35,0.65,0.35,0.50]),
        ('stat_p7_3c10',  'Stat. P=7 (0.6^3,0.4^3,0.5) [dMu<0]',     (-6.0*math.log2(0.60)+1.0)/7.0, -math.log2(0.600), 'v7', [0.60,0.60,0.60,0.40,0.40,0.40,0.50]),
    ]

    def_summary = {}
    for dtag, dlabel, h_rate, h_min, src_mode, pv in defect_rows:
        d_mat10 = np.zeros((30, 10), dtype=np.float64)
        d_hi    = np.zeros(30, dtype=np.float64)
        d_pb    = np.zeros(30, dtype=np.float64)
        for s in range(30):
            if src_mode == 'v5_old10' and s < 10:
                jp = os.path.join(V4_ADD, 'defects', f'{dtag}_s{s}.json')
                etag = f"def_{dtag}_s{s}"
            elif src_mode in ('v5_old10', 'v5_all'):
                jp = os.path.join(OUT, 'json_ni', f'def_{dtag}_s{s}.json')
                etag = f"def_{dtag}_s{s}"
            elif src_mode == 'v6':
                jp = os.path.join(OUT, 'v6_json_ni', f'def6_{dtag}_s{s:02d}.json')
                etag = f"def6_{dtag}_s{s:02d}"
            else:
                jp = os.path.join(OUT, 'v7_json_ni', f'def7_{dtag}_s{s:02d}.json')
                etag = f"def7_{dtag}_s{s:02d}"
            jd = parse_nist_json(jp)
            d_hi[s] = jd['h_assessed']
            for j, nm in enumerate(ALL_SHORTS):
                d_mat10[s, j] = jd['orig'][nm]
            d_pb[s] = ev[etag]['h_pb_bit']
        d_mat11 = np.column_stack([d_mat10, d_pb])

        pow_sc  = int(np.sum(d_hi < thr_scalar))
        pow_q10 = int(np.sum(np.any(d_mat10 < thr_vec10, axis=1)))
        pow_q11 = int(np.sum(np.any(d_mat11 < thr_vec11, axis=1)))

        # Note: for stationary random-phase U ~ Uniform{0..P-1}, exact finite-length H_inf(X_1^L)/L <= h_rate + log2(P)/L (+1.7e-6 at L=2.025M)!
        h_upper_stat = h_rate + (math.log2(len(pv)) / 2025216.0 if (pv is not None and dtag.startswith('stat_')) else 0.0)
        ov_hi_rate = int(np.sum(d_hi > h_upper_stat + 1e-12))
        ov_pb_rate = int(np.sum(d_pb > h_rate + 1e-12))
        maxpos_hi  = float(np.max(np.maximum(0.0, d_hi - h_upper_stat)))
        n_est_over = int(np.sum(np.mean(d_mat10, axis=0) > h_upper_stat))
        dmu_str = f", mu-F0={mu_periodic(pv)-F0:+.6f}" if pv is not None else ""

        def_summary[dtag] = {
            'label': dlabel, 'h_rate': h_rate, 'h_min': h_min,
            'hi_m': float(np.mean(d_hi)), 'hi_sd': float(np.std(d_hi, ddof=1)),
            'pb_m': float(np.mean(d_pb)), 'pb_sd': float(np.std(d_pb, ddof=1)),
            'comp_m': float(np.mean(d_mat10[:, 3])), 'tt_m': float(np.mean(d_mat10[:, 4])),
            'lag_m': float(np.mean(d_mat10[:, 7])), 'mmcw_m': float(np.mean(d_mat10[:, 6])),
            'pow_sc': pow_sc, 'pow_q10': pow_q10, 'pow_q11': pow_q11,
            'ov_hi_rate': ov_hi_rate, 'ov_pb_rate': ov_pb_rate,
            'maxpos_hi': maxpos_hi, 'n_est_over': n_est_over,
        }
        log(f"  {dtag:14s} | h_rate={h_rate:.4f} (h_min={h_min:.4f}{dmu_str}) | "
            f"H_I={np.mean(d_hi):.4f}+/-{np.std(d_hi,ddof=1):.4f} (over={ov_hi_rate}/30, max+={maxpos_hi:.4f}) | "
            f"EstMeans>h={n_est_over}/10 (Comp={np.mean(d_mat10[:,3]):.4f}, tT={np.mean(d_mat10[:,4]):.4f}, Lag={np.mean(d_mat10[:,7]):.4f}) | "
            f"PB={np.mean(d_pb):.4f}+/-{np.std(d_pb,ddof=1):.4f} (over={ov_pb_rate}/30) | Sc={pow_sc}/30, Q11={pow_q11}/30")

    # 3b. Multi-bit packing controls: w=3 (P=3 aligned), w=5 (P=5 aligned), w=3 (P=5 misaligned!)
    log("\n### 3b. Multi-Bit Symbol Packing Controls (Aligned w=P vs Misaligned w!=P, N=10 seeds)")
    for pmode, w_p, jdir, pfx, h_sym_rate in [
        ("pack_w3_zslot3",  3, 'v6_json_ni', 'def6', 3.0 * ((-2.0*math.log2(0.56)+1.0)/3.0)),
        ("pack_w5_p5_2p10", 5, 'v7_json_ni', 'def7', 5.0 * ((-4.0*math.log2(0.60)+1.0)/5.0)),
        ("pack_w3_p5_2p10", 3, 'v6_json_ni', 'def6', 3.0 * ((-4.0*math.log2(0.60)+1.0)/5.0)),
    ]:
        hi_l, horig_l, mcv_l, tt_l, wbs_l, pbsym_l, wpbb_l = [], [], [], [], [], [], []
        for s in range(10):
            tag = f"{pfx}_{pmode}_s{s:02d}"
            jd = parse_nist_json(os.path.join(OUT, jdir, f'{tag}.json'))
            e = ev[tag]
            hi_l.append(jd['h_assessed']); horig_l.append(jd['h_orig'])
            mcv_l.append(jd['orig']['MCV']); tt_l.append(jd['orig']['t-Tuple'])
            wbs_l.append(w_p * jd['h_bs'])
            pbsym_l.append(e['h_pb_sym']); wpbb_l.append(w_p * e['h_pb_bit'])
        ov_hi = int(np.sum(np.array(hi_l) > h_sym_rate + 1e-12))
        log(f"  {pmode:18s} (w={w_p}, True w*h_rate={h_sym_rate:.4f}): H_I={np.mean(hi_l):.4f}+/-{np.std(hi_l,ddof=1):.4f} (over={ov_hi}/10) | "
            f"MCV_sym={np.mean(mcv_l):.4f} | tTuple_sym={np.mean(tt_l):.4f} | H_orig={np.mean(horig_l):.4f} | "
            f"{w_p}*H_bs={np.mean(wbs_l):.4f} | PB_sym={np.mean(pbsym_l):.4f} | {w_p}*PB_bit={np.mean(wpbb_l):.4f}")

    # =========================================================================
    # 4. XSMB Case Study: 11-Day Order Sensitivity + Pre/Post-2017 Difference Test
    # =========================================================================
    log("\n## 4. XSMB Case Study: Order Sensitivity & Two-Era Difference Test")
    xdedup_stats = {}
    xdedup_raw = {}
    for xkey in ['xdedup_full_nat', 'xdedup_full_xs3', 'xdedup_full_opt',
                 'xdedup_pre2017_nat', 'xdedup_post2017_nat',
                 'xdedup_c0', 'xdedup_c1', 'xdedup_c2', 'xdedup_c3', 'xdedup_c4']:
        std_l, camc_hi_l = [], []
        for s in range(30):
            tag = f"{xkey}_s{s:02d}"
            jd = parse_nist_json(os.path.join(OUT, 'v6_json_ni', f'{tag}.json'))
            e = ev[tag]
            std_l.append(jd['h_assessed'])
            camc_hi_l.append(min(jd['h_orig'], e['h_camc_sym']))
        xdedup_raw[xkey] = np.array(camc_hi_l)
        xdedup_stats[xkey] = {
            'std_m': float(np.mean(std_l)), 'std_sd': float(np.std(std_l, ddof=1)),
            'camc_m': float(np.mean(camc_hi_l)), 'camc_sd': float(np.std(camc_hi_l, ddof=1)),
            'camc_lo': float(np.percentile(camc_hi_l, 2.5)), 'camc_hi': float(np.percentile(camc_hi_l, 97.5)),
        }

    xsmb_emp = {}
    for ename, rkey in [
        ('xsmb_true_nat',     'xdedup_full_nat'),
        ('xsmb_true_xs3',     'xdedup_full_xs3'),
        ('xsmb_true_opt',     'xdedup_full_opt'),
        ('xsmb_cage0',        'xdedup_c0'),
        ('xsmb_cage1',        'xdedup_c1'),
        ('xsmb_cage2',        'xdedup_c2'),
        ('xsmb_cage3',        'xdedup_c3'),
        ('xsmb_cage4',        'xdedup_c4'),
        ('xsmb_pre2017_nat',  'xdedup_pre2017_nat'),
        ('xsmb_post2017_nat', 'xdedup_post2017_nat'),
    ]:
        jd = parse_nist_json(os.path.join(OUT, 'xsmb', f'{ename}_ni.json'))
        e = ev[ename]
        chi = min(jd['h_orig'], e['h_camc_sym'])
        xsmb_emp[ename] = {'L': e['L'], 'std_hi': jd['h_assessed'], 'h_orig': jd['h_orig'],
                           'mcv': jd['orig']['MCV'], 'tt': jd['orig']['t-Tuple'],
                           'pb': e['h_pb_sym'], 'camc_sym': e['h_camc_sym'], 'camc_hi': chi}

    # Check 11-day secondary order (minhngoc) & extreme all-sorted stress test!
    for xtag in ['xsmb_alt11_mn_nat', 'xsmb_allsorted_nat']:
        jd = parse_nist_json(os.path.join(OUT, 'v7_json_ni', f'{xtag}.json'))
        e = ev[xtag]
        chi = min(jd['h_orig'], e['h_camc_sym'])
        base = xsmb_emp['xsmb_true_nat']
        log(f"  Order sensitivity {xtag:20s}: Std_HI={jd['h_assessed']:.4f} (d={jd['h_assessed']-base['std_hi']:+.4f}) | "
            f"H_orig={jd['h_orig']:.4f} (MCV={jd['orig']['MCV']:.4f}, tT={jd['orig']['t-Tuple']:.4f}) | "
            f"CAMC_sym={e['h_camc_sym']:.4f} | CAMC_HI={chi:.4f} (d={chi-base['camc_hi']:+.4f}) | PB_sym={e['h_pb_sym']:.4f}")

    diffs_era = np.subtract.outer(xdedup_raw['xdedup_pre2017_nat'], xdedup_raw['xdedup_post2017_nat']).ravel()
    obs_era_d = xsmb_emp['xsmb_pre2017_nat']['camc_hi'] - xsmb_emp['xsmb_post2017_nat']['camc_hi']
    p_era_two = float(np.mean(np.abs(diffs_era - np.mean(diffs_era)) >= abs(obs_era_d - np.mean(diffs_era))))
    log(f"  Two-era difference D = H_pre - H_post = {obs_era_d:+.4f} vs 900-pair ref: mean={np.mean(diffs_era):+.4f}+/-{np.std(diffs_era):.4f}, "
        f"95% Type-7=[{np.percentile(diffs_era,2.5):+.4f}, {np.percentile(diffs_era,97.5):+.4f}], two-sided p={p_era_two:.4f}")

    with open(os.path.join(WORK, 'v7_report.md'), 'w', encoding='utf-8') as f:
        f.write('\n'.join(lines) + '\n')

    # =========================================================================
    # 5. Regenerate All 4 Publication-Grade Figures (300-DPI PNG + Vector PDF)
    # =========================================================================
    cb8008 = compute_all_8008_w4_codebooks(TH)

    # --- FIGURE 1: Boolean Codebook Geometry (O_P(L^{-1/4}) boundary floor!) ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.0), gridspec_kw={'width_ratios': [1.35, 1.0]}, constrained_layout=True)
    for w_band in range(2, 9):
        ks_in_w = [k for k in range(2, 65) if TH['natural_k'].get(str(k), {}).get('w') == w_band and (1 << w_band) != k]
        if w_band >= 7:
            ks_in_w = sorted([int(k) for k, v in TH['natural_k'].items() if v['w'] == w_band and (1 << w_band) != int(k)])
        if ks_in_w:
            xs = [math.log2(k) for k in ks_in_w]
            ys = [TH['natural_k'][str(k)]['loss_pct'] for k in ks_in_w]
            lbl = 'Exact asymptotic loss (Theorem 1, $\\mathcal{C}_{\\mathrm{nat}}$)' if w_band == 2 else None
            ax1.plot(xs, ys, '-', color='#1f4e79', lw=1.3, alpha=0.85, label=lbl, zorder=2)
    for p2 in range(1, 9):
        ax1.axvline(p2, color='#cccccc', ls=':', lw=0.8, zorder=1)
    ks_non2 = [k for k in ks_30 if (k & (k - 1)) != 0]
    ks_pow2 = [k for k in ks_30 if (k & (k - 1)) == 0]
    ax1.errorbar([math.log2(k) for k in ks_non2], [ksweep_stats[k]['loss_std_m'] for k in ks_non2],
                 yerr=[ksweep_stats[k]['loss_std_sd'] for k in ks_non2], fmt='o', color='#c0392b',
                 markersize=4.2, capsize=2.0, lw=0.9, label='Standard SP 800-90B ($k \\neq 2^w$, $M=10$)', zorder=4)
    ax1.errorbar([math.log2(k) for k in ks_pow2], [ksweep_stats[k]['loss_std_m'] for k in ks_pow2],
                 yerr=[ksweep_stats[k]['loss_std_sd'] for k in ks_pow2], fmt='s', color='#27ae60',
                 markersize=4.5, capsize=2.0, lw=0.9, label='Standard SP 800-90B ($k = 2^w$, $O_P(L^{-1/4})$ shortfall)', zorder=4)
    ax1.errorbar([math.log2(k) for k in ks_non2], [ksweep_stats[k]['loss_camc_m'] for k in ks_non2],
                 yerr=[ksweep_stats[k]['loss_camc_sd'] for k in ks_non2], fmt='^', color='#2980b9',
                 markersize=4.2, capsize=2.0, lw=0.9, label='Baseline-calibrated $H_I^{\\mathrm{CAMC}}$ ($k \\neq 2^w$, $M=10$)', zorder=5)
    ax1.annotate('$k=10$\n(57.5%)', xy=(math.log2(10), 57.5), xytext=(math.log2(10)+0.22, 66.5),
                 fontsize=7.8, arrowprops=dict(arrowstyle='->', lw=0.7, color='#444444'))
    ax1.annotate('$k=192, w=8$\n(64/64 blocks active,\n26.4% loss)', xy=(math.log2(192), 26.44), xytext=(6.22, 49.0),
                 fontsize=7.6, arrowprops=dict(arrowstyle='->', lw=0.7, color='#444444'))
    ax1.set_xlim(1.3, 8.25); ax1.set_ylim(-2, 88)
    ax1.set_xticks([2, 3, 4, 5, 6, 7, 8])
    ax1.set_xticklabels(['$4$\n($w=2$)', '$8$\n($w=3$)', '$16$\n($w=4$)', '$32$\n($w=5$)', '$64$\n($w=6$)', '$128$\n($w=7$)', '$256$\n($w=8$)'])
    ax1.set_xlabel('Alphabet size $k$ on logarithmic scale $\\log_2 k$ ($L = 10^6$ samples)')
    ax1.set_ylabel('Assessed min-entropy gap vs. $\\log_2 k$ (%)')
    ax1.set_title('(a) Encoding-induced assessment gap across $2 \\leq w \\leq 8$')
    ax1.legend(loc='upper right', fontsize=7.2, frameon=True, framealpha=0.95, edgecolor='#dddddd')

    all_h = np.array(cb8008['all_h'])
    ax2.hist(all_h, bins=28, color='#bdc3c7', edgecolor='#7f8c8d', lw=0.6, alpha=0.85,
             label='All $\\binom{16}{10}=8,008$ 4-bit codebooks')
    markers = [
        (TH['codebooks_k10_w4']['min']['w_hbs_inf'], '#7f8c8d', '--', 'Global min ($1.217$, 24 codebooks)'),
        (TH['codebooks_k10_w4']['nat']['w_hbs_inf'], '#c0392b', '-',  'Natural / Gray BCD ($1.414$)'),
        (TH['codebooks_k10_w4']['xs3']['w_hbs_inf'], '#27ae60', '-',  'Excess-3 orbit ($1.981$, 4 balanced)'),
        (TH['codebooks_k10_w4']['opt']['w_hbs_inf'], '#1f4e79', '-',  'Global max orbit $\\mathcal{C}^*$ ($2.345$, 24)'),
    ]
    for xv, col, ls_s, lbl in markers:
        ax2.axvline(xv, color=col, ls=ls_s, lw=1.6, label=lbl)
    ax2.set_ylim(0, 1550)
    ax2.set_xlabel('Asymptotic bitstring bound $4 H_{\\mathrm{bs}}^{\\infty}(\\mathcal{C})$ (bits/sample)')
    ax2.set_ylabel('Number of 4-bit codebooks $\\mathcal{C} \\subset \\mathbb{F}_2^4$')
    ax2.set_title('(b) Exact landscape of all 8,008 codebooks ($k=10, w=4$)')
    ax2.legend(loc='upper right', fontsize=7.1, frameon=True, framealpha=0.95, edgecolor='#dddddd')
    for base in [os.path.join(FIG_DIR, 'fig1_encoding_penalty'), os.path.join(ART, 'fig1_encoding_penalty')]:
        fig.savefig(base + '.pdf'); fig.savefig(base + '.png', dpi=300)
    plt.close(fig)

    # --- FIGURE 2: Jointly-Conditioned Stopping-Order Polya-Aeppli + PB-tTuple ---
    fig, ax = plt.subplots(figsize=(7.0, 3.9), constrained_layout=True)
    L_dense = np.linspace(450000, 4150000, 220)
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

    jpa_mean, _, jpa_q05, jpa_q95, _ = joint_ttuple_curve(L_dense, use_polya=True, exact_clump_01=True)
    ax.fill_between(L_dense / 1e6, jpa_q05, jpa_q95, color='#3498db', alpha=0.18,
                    label='Joint Pólya–Aeppli model (5%–95%, $35 \\leq C_t \\leq 68$)')
    ax.plot(L_dense / 1e6, jpa_mean, color='#1f4e79', lw=1.8, label='Joint Pólya–Aeppli approximation')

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
    ax.set_xlim(0.42, 4.20); ax.set_ylim(0.905, 0.984)
    ax.set_xlabel('Binary sequence length $L$ ($\\times 10^6$ bits)')
    ax.set_ylabel('Estimated min-entropy (bits/bit)')
    ax.legend(loc='upper left', ncol=2, fontsize=6.9, frameon=True, framealpha=0.95, edgecolor='#dddddd')
    for base in [os.path.join(FIG_DIR, 'fig2_ttuple_sawtooth'), os.path.join(ART, 'fig2_ttuple_sawtooth')]:
        fig.savefig(base + '.pdf'); fig.savefig(base + '.png', dpi=300)
    plt.close(fig)

    # --- FIGURE 3: Archived Clean-Split Null + Stationary Coprime Blind Spots (both dMu > 0 and dMu < 0!) ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.0), gridspec_kw={'width_ratios': [1.0, 1.38]}, constrained_layout=True)
    bins_fd = np.linspace(0.815, 0.935, 14)
    ax1.hist(cal_hi, bins=bins_fd, density=True, color='#3498db', alpha=0.38, edgecolor='#1f4e79', lw=0.7,
             label='Calibration SHA-256 CTR ($M_{\\mathrm{cal}}=500$)')
    xs_kde = np.linspace(0.815, 0.935, 250)
    ax1.plot(xs_kde, gaussian_kde(hold_hi)(xs_kde), color='#1f4e79', lw=1.7,
             label='Holdout SHA-256 CTR ($M_{\\mathrm{hold}}=500$)')
    ax1.plot(xs_kde, gaussian_kde(os7_hi)(xs_kde), color='#27ae60', ls='--', lw=1.6,
             label='Archived OS-RNG (/dev/urandom, $M_{\\mathrm{OS}}=100$)')
    ax1.axvline(thr_scalar, color='#c0392b', ls=':', lw=1.5, label=f'5% scalar cutoff ({thr_scalar:.4f})')
    ax1.set_ylim(0, 28.5)
    ax1.set_xlabel('Initial min-entropy $H_I$ at $L = 2,025,216$ bits')
    ax1.set_ylabel('Probability density')
    ax1.set_title(f'(a) Clean-split null (holdout KS $p={ks_hold.pvalue:.2f}$, OS $p={ks_os7.pvalue:.2f}$)', fontsize=9.4)
    ax1.legend(loc='upper left', fontsize=6.9, frameon=True, framealpha=0.95, edgecolor='#dddddd')

    blind_models = [
        ('zslot3_060',   'P=3\n$\\delta=0.06$'),
        ('stat_p5_2p10', 'Stat. P=5\n$0.10$ ($\\Delta\\mu>0$)'),
        ('stat_p5_2p15', 'Stat. P=5\n$0.15$ ($\\Delta\\mu<0$)'),
        ('stat_p7_3p10', 'Stat. P=7\n$0.10$ ($\\Delta\\mu>0$)'),
        ('stat_p7_3p15', 'Stat. P=7\n$0.15$ ($\\Delta\\mu<0$)'),
        ('stat_p7_3c10', 'Stat. P=7\n$0.6^3,0.4^3$ ($<0$)'),
    ]
    xp = np.arange(len(blind_models))
    wb = 0.24
    true_hb  = [def_summary[k]['h_rate'] for k, _ in blind_models]
    std_hi_v = [def_summary[k]['hi_m'] for k, _ in blind_models]
    std_hi_e = [def_summary[k]['hi_sd'] for k, _ in blind_models]
    pb_v     = [def_summary[k]['pb_m'] for k, _ in blind_models]
    pb_e     = [def_summary[k]['pb_sd'] for k, _ in blind_models]

    ax2.bar(xp - wb, true_hb, width=wb, color='#7f8c8d', edgecolor='#444444', lw=0.6, label='True entropy rate $\\bar{h}_{\\infty}^{(L)}$')
    ax2.bar(xp,      std_hi_v, yerr=std_hi_e, capsize=2.0, width=wb, color='#c0392b', edgecolor='#7b241c', lw=0.6,
            label='Unmodified SP 800-90B $H_I$ ($N=30$)')
    ax2.bar(xp + wb, pb_v, yerr=pb_e, capsize=2.0, width=wb, color='#27ae60', edgecolor='#1e8449', lw=0.6,
            label='Proposed PB-tTuple ($N=30$)')
    ax2.set_xticks(xp)
    ax2.set_xticklabels([lbl for _, lbl in blind_models], fontsize=7.4)
    ax2.set_ylim(0.55, 1.15)
    ax2.set_ylabel('Min-entropy (bits/bit)')
    ax2.set_title('(b) Stationary coprime blind spots ($\\Delta\\mu > 0$ and $\\Delta\\mu < 0$) vs. PB-tTuple', fontsize=9.3)
    ax2.legend(loc='upper right', ncol=2, fontsize=6.9, frameon=True, framealpha=0.95, edgecolor='#dddddd')
    for base in [os.path.join(FIG_DIR, 'fig3_null_calibration'), os.path.join(ART, 'fig3_null_calibration')]:
        fig.savefig(base + '.pdf'); fig.savefig(base + '.png', dpi=300)
    plt.close(fig)

    # --- FIGURE 4: XSMB Case Study with Neutral Historical Era Labels ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 3.8), gridspec_kw={'width_ratios': [1.02, 1.25]}, constrained_layout=True)
    cb_items = [
        ('xsmb_true_nat', 'xdedup_full_nat', 'Natural BCD\n$\\mathcal{C}_{\\mathrm{nat}}$'),
        ('xsmb_true_xs3', 'xdedup_full_xs3', 'Excess-3 BCD\n$\\mathcal{C}_{\\mathrm{XS3}}$'),
        ('xsmb_true_opt', 'xdedup_full_opt', 'Optimal 4-bit\n$\\mathcal{C}^*$'),
    ]
    xp1 = np.arange(3)
    emp_std3 = [xsmb_emp[ek]['std_hi'] for ek, _, _ in cb_items]
    emp_cam3 = [xsmb_emp[ek]['camc_hi'] for ek, _, _ in cb_items]
    ref_cam3 = [xdedup_stats[rk]['camc_m'] for _, rk, _ in cb_items]
    ref_e_lo = [xdedup_stats[rk]['camc_m'] - xdedup_stats[rk]['camc_lo'] for _, rk, _ in cb_items]
    ref_e_hi = [xdedup_stats[rk]['camc_hi'] - xdedup_stats[rk]['camc_m'] for _, rk, _ in cb_items]

    ax1.bar(xp1 - 0.22, emp_std3, width=0.22, color='#c0392b', label='Empirical standard 90B $H_I$')
    ax1.bar(xp1,        emp_cam3, width=0.22, color='#1f4e79', label='Empirical $H_I^{\\mathrm{CAMC}}$')
    ax1.errorbar(xp1 + 0.22, ref_cam3, yerr=[ref_e_lo, ref_e_hi], fmt='s', color='#2980b9',
                 markersize=4.8, capsize=3.0, lw=1.1, label='Tier-dedup ref. $H_I^{\\mathrm{CAMC}}$ (95%)')
    ax1.axhline(math.log2(10), color='#27ae60', ls='--', lw=1.0, label='$\\log_2 10 = 3.322$')
    ax1.set_xticks(xp1)
    ax1.set_xticklabels([lbl for _, _, lbl in cb_items], fontsize=8.0)
    ax1.set_ylim(0.9, 4.18)
    ax1.set_ylabel('Assessed min-entropy (bits/symbol)')
    ax1.set_title('(a) Codebook sensitivity & matched tier-dedup ref.')
    ax1.legend(loc='upper left', ncol=2, fontsize=6.8, frameon=True, framealpha=0.95, edgecolor='#dddddd')

    cage_keys = [('xsmb_cage0', 'xdedup_c0', 'Ch. $C_0$\n(213k)'),
                 ('xsmb_cage1', 'xdedup_c1', 'Ch. $C_1$\n(213k)'),
                 ('xsmb_cage2', 'xdedup_c2', 'Ch. $C_2$\n(181k)'),
                 ('xsmb_cage3', 'xdedup_c3', 'Ch. $C_3$\n(158k)'),
                 ('xsmb_cage4', 'xdedup_c4', 'Ch. $C_4$\n(79k)'),
                 ('xsmb_pre2017_nat',  'xdedup_pre2017_nat',  'Pre-2017\n(465k)'),
                 ('xsmb_post2017_nat', 'xdedup_post2017_nat', 'From 2017\n(379k)')]
    xp2 = np.arange(len(cage_keys))
    ref_m2  = [xdedup_stats[rk]['camc_m'] for _, rk, _ in cage_keys]
    ref_lo2 = [xdedup_stats[rk]['camc_m'] - xdedup_stats[rk]['camc_lo'] for _, rk, _ in cage_keys]
    ref_hi2 = [xdedup_stats[rk]['camc_hi'] - xdedup_stats[rk]['camc_m'] for _, rk, _ in cage_keys]
    emp_c2  = [xsmb_emp[ek]['camc_hi'] for ek, _, _ in cage_keys]
    emp_s2  = [xsmb_emp[ek]['std_hi'] for ek, _, _ in cage_keys]

    ax2.errorbar(xp2 - 0.08, ref_m2, yerr=[ref_lo2, ref_hi2], fmt='s', color='#2980b9', markersize=4.5,
                 capsize=2.6, lw=1.05, label='Tier-dedup ref. $H_I^{\\mathrm{CAMC}}$ (95%, $M=30$)')
    ax2.plot(xp2 + 0.08, emp_c2, 'o', color='#27ae60', markersize=5.4, label='Empirical $H_I^{\\mathrm{CAMC}}$')
    ax2.plot(xp2, emp_s2, 'v', color='#c0392b', markersize=4.8, label='Empirical standard 90B $H_I$')
    ax2.axvline(4.5, color='#aaaaaa', ls=':', lw=0.9)
    ax2.axhline(math.log2(10), color='#7f8c8d', ls=':', lw=0.9)
    ax2.set_xticks(xp2)
    ax2.set_xticklabels([lbl for _, _, lbl in cage_keys], fontsize=7.5)
    ax2.set_ylim(1.20, 3.52)
    ax2.set_ylabel('Assessed min-entropy (bits/digit)')
    ax2.set_title('(b) De-multiplexed channels $C_0\\dots C_4$ & pre/from-2017 split')
    ax2.legend(loc='center right', fontsize=6.9, frameon=True, framealpha=0.95, edgecolor='#dddddd')

    for base in [os.path.join(FIG_DIR, 'fig4_xsmb_case_study'), os.path.join(ART, 'fig4_xsmb_case_study')]:
        fig.savefig(base + '.pdf'); fig.savefig(base + '.png', dpi=300)
    plt.close(fig)
    log("\nRegenerated all 4 V7 figures (PDF + 300-DPI PNG) successfully!")

if __name__ == '__main__':
    main()
