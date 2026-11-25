# -*- coding: utf-8 -*-
"""Complete V8 Mathematical, Interval-Certificate & Experimental Audit + Updated Figure 3."""
import csv
import json
import math
import os
import numpy as np
from scipy.stats import ks_2samp, mannwhitneyu, gaussian_kde, beta

WORK = os.environ.get('NIST90B_WORK', '.')
ART = os.environ.get('NIST90B_OUT', '.')
OLD_NIST = os.path.join(os.environ.get('NIST90B_ROOT', '.'), 'reports\\90b_v3_nist')
OUT = os.path.join(WORK, 'out')
FIG_DIR = os.path.join(WORK, 'figures')
os.environ['MPLCONFIGDIR'] = os.path.join(WORK, 'mpl_cache')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams.update({
    'font.family': 'serif',
    'font.serif': ['Times New Roman', 'DejaVu Serif'],
    'mathtext.fontset': 'stix',
    'font.size': 9.2,
    'axes.labelsize': 9.6,
    'axes.titlesize': 9.5,
    'xtick.labelsize': 8.1,
    'ytick.labelsize': 8.5,
    'legend.fontsize': 7.0,
    'axes.linewidth': 0.8,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
})

from analyze_and_plot_v5 import parse_nist_json, ALL_SHORTS
from analyze_and_plot_v7 import load_eval_csv, mu_periodic, clopper_pearson_ci

def main():
    with open(os.path.join(WORK, 'corollary1_424_certificate.json'), 'r', encoding='utf-8') as f:
        CERT = json.load(f)

    ev = {
        **load_eval_csv(os.path.join(OUT, 'all_v5_eval.csv')),
        **load_eval_csv(os.path.join(OUT, 'all_v6_eval.csv')),
        **load_eval_csv(os.path.join(OUT, 'all_v7_eval.csv')),
        **load_eval_csv(os.path.join(OUT, 'all_v8_eval.csv')),
    }

    lines = ["# V8 Complete Audit Report (mpmath.iv 424-Pair Certificate, Delta/Length Sweep & Exact Bounds)\n"]
    def log(s=""):
        print(s)
        lines.append(s)

    # 1. Print Tightest Certified Pair per w in {4, 5, 7, 8} + Boundary Pairs for Appendix B Table!
    log("## 1. Certified `mpmath.iv` (dps=35) Interval Summary per Word Width w in {4, 5, 7, 8}")
    log(f"  Engine: {CERT['arithmetic_engine']}")
    log(f"  Total pairs: {CERT['total_certified_pairs']}/424 | All strictly disjoint: {CERT['all_intervals_strictly_disjoint']}")
    log(f"  Global min separation gap: {CERT['minimum_separation_gap_across_all_424']:.8e} at {CERT['minimum_gap_pair']}")
    for wv in [4, 5, 7, 8]:
        sub = [p for p in CERT['pairs'] if p['w'] == wv]
        mp = min(sub, key=lambda x: x['strict_separation_gap'])
        bp = [p for p in sub if p['k'] == (1 << wv) - 1][0]
        for tag_lbl, entry in [(f"w={wv} min-gap", mp), (f"w={wv} k=2^w-1", bp)]:
            c1s = str(entry['C1']) if len(entry['C1']) <= 8 else f"0..{entry['k']-1}"
            # Describe C2 compactly (which elements excluded or included):
            if entry['k'] >= (1 << wv) - 2:
                excl = sorted(set(range(1 << wv)) - set(entry['C2']))
                c2s = f"F_2^{wv} \\ {excl}"
            else:
                c2s = f"{entry['C2'][:4]}..{entry['C2'][-3:]} (len={len(entry['C2'])})"
            log(f"  {tag_lbl:14s} (w={wv}, k={entry['k']:3d}): C1={c1s} -> {entry['mu1_interval_f64_outward']} | "
                f"C2={c2s} -> {entry['mu2_interval_f64_outward']} | gap={entry['strict_separation_gap']:.6e}")

    # 2. Asymptotic H_Compression^inf for negative-Delta_mu profiles (confirming Nhom 2 §3.4!)
    log("\n## 2. Exact Asymptotic H_Compression^inf vs True Rate for Negative-Delta_mu Profiles")
    F0 = mu_periodic([0.5])
    # Load F(p) inversion via exact G_inf
    n_arr = np.arange(2, 15000, dtype=np.float64)
    lg_coef = np.log2(1.0 - 1.0 / (n_arr * n_arr))
    def G_inf(z):
        if z <= 0.0 or z >= 1.0: return 0.0
        q = 1.0 - z
        return float(q + np.sum(lg_coef * (q ** n_arr)))
    def F_64(p):
        return G_inf(p) + 63.0 * G_inf((1.0 - p) / 63.0)
    def inv_H_comp(mu_val):
        if mu_val >= F0: return 1.0
        lo, hi = 1.0 / 64.0, 1.0
        for _ in range(70):
            mid = 0.5 * (lo + hi)
            if F_64(mid) > mu_val: lo = mid
            else: hi = mid
        return -math.log2(0.5 * (lo + hi)) / 6.0

    for nm, pv in [
        ('P=5 (0.65,0.35)^2,0.5',   [0.65,0.35,0.65,0.35,0.50]),
        ('P=7 (0.65,0.35)^3,0.5',   [0.65,0.35,0.65,0.35,0.65,0.35,0.50]),
        ('P=7 (0.60^3,0.40^3,0.5)', [0.60,0.60,0.60,0.40,0.40,0.40,0.50]),
        ('P=5 (0.80,0.20)^2,0.5',   [0.80,0.20,0.80,0.20,0.50]),
        ('P=7 (0.80,0.20)^3,0.5',   [0.80,0.20,0.80,0.20,0.80,0.20,0.50]),
    ]:
        mv = mu_periodic(pv)
        hc = inv_H_comp(mv)
        hr = sum(-math.log2(max(x, 1.0 - x)) for x in pv) / len(pv)
        log(f"  {nm:26s}: mu_inf={mv:.8f}, dMu={mv-F0:+.8f}, H_Comp^inf={hc:.6f} vs h_rate={hr:.6f}")

    # 3. Clean-Split Null + Delta-Sweep + Stationary Blind-Spot Summary & Updated 3-Panel Figure 3
    log("\n## 3. Stationary Amplitude-Sweep, Length-Contraction & Exact Lower/Upper Bound Verification")
    cal_hi  = np.zeros(500, dtype=np.float64)
    cal_m10 = np.zeros((500, 10), dtype=np.float64)
    cal_pb  = np.zeros(500, dtype=np.float64)
    pb_mc500_map = {}
    with open(os.path.join(OUT, 'v6_mc500_pb.csv'), 'r', encoding='utf-8') as f:
        for row in csv.DictReader(f):
            pb_mc500_map[int(row['tag'].split('_s')[1])] = float(row['h_pb_bit'])
    for s in range(500):
        jp = os.path.join(OLD_NIST, 'json_mc100', f'seed_{s}.json') if s < 100 else os.path.join(OUT, 'json_ni', f'mc500_s{s}.json')
        jd = parse_nist_json(jp)
        cal_hi[s] = jd['h_assessed']
        for j, nm in enumerate(ALL_SHORTS): cal_m10[s, j] = jd['orig'][nm]
        cal_pb[s] = pb_mc500_map[s]
    cal_m11 = np.column_stack([cal_m10, cal_pb])

    hold_hi = np.array([parse_nist_json(os.path.join(OUT, 'v6_json_ni', f'holdout_s{s:04d}.json'))['h_assessed'] for s in range(1000, 1500)])
    os7_hi  = np.array([parse_nist_json(os.path.join(OUT, 'v7_json_ni', f'osrng7_s{s:03d}.json'))['h_assessed'] for s in range(100)])
    ks_hold = ks_2samp(cal_hi, hold_hi)
    ks_os7  = ks_2samp(cal_hi, os7_hi)
    thr_scalar = float(np.sort(cal_hi)[24])  # 25th smallest order statistic H_{I,(25)}!
    q11_best = 0.00601
    thr_vec11 = np.quantile(cal_m11, q11_best, axis=0)

    def eval_stat_model(pfx, jdir, pv, L):
        P = len(pv)
        q = L // P; rem = L % P
        per_slot = [-math.log2(max(p, 1.0 - p)) for p in pv]
        h_u = [q * sum(per_slot) + sum(per_slot[(u + r) % P] for r in range(rem)) for u in range(P)]
        L_low = min(h_u) / L
        U_up  = (min(h_u) + math.log2(P)) / L
        his, pbs, comps, tts = [], [], [], []
        m10 = np.zeros((30, 10))
        for s in range(30):
            tag = f'{pfx}_s{s:02d}'
            jd = parse_nist_json(os.path.join(OUT, jdir, f'{tag}.json'))
            his.append(jd['h_assessed'])
            pbs.append(ev[tag]['h_pb_bit'])
            comps.append(jd['orig']['Compression'])
            tts.append(jd['orig']['t-Tuple'])
            for j, nm in enumerate(ALL_SHORTS): m10[s, j] = jd['orig'][nm]
        m11 = np.column_stack([m10, pbs])
        pow_sc  = int(np.sum(np.array(his) < thr_scalar))
        pow_q11 = int(np.sum(np.any(m11 < thr_vec11, axis=1)))
        return {
            'h_rate': sum(per_slot) / P, 'L_low': L_low, 'U_up': U_up,
            'dmu': mu_periodic(pv) - F0,
            'hi_m': float(np.mean(his)), 'hi_sd': float(np.std(his, ddof=1)),
            'pb_m': float(np.mean(pbs)), 'pb_sd': float(np.std(pbs, ddof=1)),
            'pb_max': float(np.max(pbs)),
            'comp_m': float(np.mean(comps)), 'tt_m': float(np.mean(tts)),
            'ov_hi_up': int(np.sum(np.array(his) > U_up)),
            'ov_pb_low': int(np.sum(np.array(pbs) > L_low)),
            'undec_pb': int(np.sum((np.array(pbs) > L_low) & (np.array(pbs) <= U_up))),
            'maxpos_hi': float(np.max(np.maximum(0.0, np.array(his) - U_up))),
            'n_est_gt': int(np.sum(np.mean(m10, axis=0) > U_up)),
            'pow_sc': pow_sc, 'pow_q11': pow_q11,
        }

    sweep_pts = [
        (0.03, 'def8_stat_p5_2p03', 'v8_json_ni'),
        (0.04, 'def8_stat_p5_2p04', 'v8_json_ni'),
        (0.05, 'def8_stat_p5_2p05', 'v8_json_ni'),
        (0.06, 'def8_stat_p5_2p06', 'v8_json_ni'),
        (0.07, 'def8_stat_p5_2p07', 'v8_json_ni'),
        (0.08, 'def8_stat_p5_2p08', 'v8_json_ni'),
        (0.10, 'def7_stat_p5_2p10', 'v7_json_ni'),
        (0.15, 'def7_stat_p5_2p15', 'v7_json_ni'),
        (0.30, 'def8_stat_p5_2p30', 'v8_json_ni'),
    ]
    sw_res = {}
    for dv, pfx, jdir in sweep_pts:
        r = eval_stat_model(pfx, jdir, [0.5+dv, 0.5-dv, 0.5+dv, 0.5-dv, 0.5], 2025216)
        sw_res[dv] = r
        log(f"  Sweep L=2.03M d={dv:.2f}: L_low={r['L_low']:.6f}, U_up={r['U_up']:.6f} | "
            f"HI={r['hi_m']:.4f}+/-{r['hi_sd']:.4f} (HI>U_up: {r['ov_hi_up']:2d}/30, max+={r['maxpos_hi']:.4f}) | "
            f"PB={r['pb_m']:.4f}+/-{r['pb_sd']:.4f} (max={r['pb_max']:.4f}, PB>L_low: {r['ov_pb_low']}/30) | Sc={r['pow_sc']}/30, Q11={r['pow_q11']}/30")

    sw_8m = {}
    for dv, pfx in [(0.04, 'def8_L8M_stat_p5_2p04'), (0.05, 'def8_L8M_stat_p5_2p05')]:
        r = eval_stat_model(pfx, 'v8_json_ni', [0.5+dv, 0.5-dv, 0.5+dv, 0.5-dv, 0.5], 8100864)
        sw_8m[dv] = r
        log(f"  Sweep L=8.10M d={dv:.2f}: L_low={r['L_low']:.6f} | HI={r['hi_m']:.4f}+/-{r['hi_sd']:.4f} (HI>U_up: {r['ov_hi_up']:2d}/30) | "
            f"PB={r['pb_m']:.4f}+/-{r['pb_sd']:.4f} (max={r['pb_max']:.4f}, PB>L_low: {r['ov_pb_low']}/30)")

    # Also summarize the 7 main stationary models + P=8 + P=3 for Figure 3c!
    p3_js = [parse_nist_json(os.path.join(OUT, 'json_ni', f'def_zslot3_060_s{s}.json')) for s in range(30)]
    p3_pbs = [ev[f'def_zslot3_060_s{s}']['h_pb_bit'] for s in range(30)]
    bar_models = [
        ('P=3\n$\\delta=0.06$', (-2*math.log2(0.56)+1)/3, float(np.mean([x['h_assessed'] for x in p3_js])), float(np.std([x['h_assessed'] for x in p3_js], ddof=1)), float(np.mean(p3_pbs)), float(np.std(p3_pbs, ddof=1))),
    ]
    for lbl, pfx, jdir, pv in [
        ('Stat. P=5\n$0.10$ ($>0$)',       'def7_stat_p5_2p10', 'v7_json_ni', [0.60,0.40,0.60,0.40,0.50]),
        ('Stat. P=5\n$0.15$ ($<0$)',       'def7_stat_p5_2p15', 'v7_json_ni', [0.65,0.35,0.65,0.35,0.50]),
        ('Stat. P=7\n$0.10$ ($>0$)',       'def7_stat_p7_3p10', 'v7_json_ni', [0.60,0.40,0.60,0.40,0.60,0.40,0.50]),
        ('Stat. P=7\n$0.15$ ($<0$)',       'def7_stat_p7_3p15', 'v7_json_ni', [0.65,0.35,0.65,0.35,0.65,0.35,0.50]),
        ('Stat. P=7\n$0.6^3,0.4^3$ ($<0$)','def7_stat_p7_3c10', 'v7_json_ni', [0.60,0.60,0.60,0.40,0.40,0.40,0.50]),
    ]:
        r = eval_stat_model(pfx, jdir, pv, 2025216)
        bar_models.append((lbl, r['h_rate'], r['hi_m'], r['hi_sd'], r['pb_m'], r['pb_sd']))

    r_p8 = eval_stat_model('def8_stat_p8_2c10', 'v8_json_ni', [0.60,0.60,0.40,0.40,0.50,0.50,0.50,0.50], 2025216)
    log(f"  Stat P=8 coset-bal (gcd(8,6)=2): L_low={r_p8['L_low']:.6f}, HI={r_p8['hi_m']:.4f}+/-{r_p8['hi_sd']:.4f} (HI>U_up: {r_p8['ov_hi_up']}/30) | PB={r_p8['pb_m']:.4f} (max={r_p8['pb_max']:.4f}, PB>L_low: {r_p8['ov_pb_low']}/30) | Sc={r_p8['pow_sc']}/30, Q11={r_p8['pow_q11']}/30")

    with open(os.path.join(WORK, 'v8_report.md'), 'w', encoding='utf-8') as f:
        f.write('\n'.join(lines) + '\n')

    # --- Regenerate 3-Panel FIGURE 3: (a) Clean-Split Null, (b) Delta-Sweep & L-Contraction, (c) Stationary Blind Spots ---
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(12.6, 3.85), gridspec_kw={'width_ratios': [0.95, 1.05, 1.25]}, constrained_layout=True)

    # Panel (a)
    bins_fd = np.linspace(0.815, 0.935, 14)
    ax1.hist(cal_hi, bins=bins_fd, density=True, color='#3498db', alpha=0.38, edgecolor='#1f4e79', lw=0.7,
             label='Cal. SHA-256 ($M_{\\mathrm{cal}}=500$)')
    xs_kde = np.linspace(0.815, 0.935, 250)
    ax1.plot(xs_kde, gaussian_kde(hold_hi)(xs_kde), color='#1f4e79', lw=1.6,
             label='Holdout ($M_{\\mathrm{hold}}=500$)')
    ax1.plot(xs_kde, gaussian_kde(os7_hi)(xs_kde), color='#27ae60', ls='--', lw=1.5,
             label='Archived OS-RNG ($M_{\\mathrm{OS}}=100$)')
    ax1.axvline(thr_scalar, color='#c0392b', ls=':', lw=1.4, label=f'$H_{{I,(25)}}={thr_scalar:.4f}$')
    ax1.set_ylim(0, 29.0)
    ax1.set_xlabel('Initial min-entropy $H_I$ ($L = 2.03\\times 10^6$)')
    ax1.set_ylabel('Probability density')
    ax1.set_title(f'(a) Clean-split null (KS $p={ks_hold.pvalue:.2f}, {ks_os7.pvalue:.2f}$)', fontsize=9.2)
    ax1.legend(loc='upper left', fontsize=6.6, frameon=True, framealpha=0.95, edgecolor='#dddddd')

    # Panel (b): Amplitude sweep delta in [0.03, 0.15] + L=8.10M contraction!
    ds_plot = [0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.10, 0.15]
    d_fine = np.linspace(0.025, 0.155, 100)
    h_fine = (4.0 * (-np.log2(0.5 + d_fine)) + 1.0) / 5.0
    ax2.plot(d_fine, h_fine, '--', color='#333333', lw=1.3, label='True rate $\\bar{h}_{\\infty}^{(L)}$')
    ax2.errorbar(ds_plot, [sw_res[d]['hi_m'] for d in ds_plot], yerr=[sw_res[d]['hi_sd'] for d in ds_plot],
                 fmt='o-', color='#c0392b', markersize=4.2, capsize=2.0, lw=1.2,
                 label='Standard $H_I$ ($L=2.03\\times 10^6$)')
    ax2.errorbar([0.04, 0.05], [sw_8m[d]['hi_m'] for d in [0.04, 0.05]], yerr=[sw_8m[d]['hi_sd'] for d in [0.04, 0.05]],
                 fmt='D--', color='#8e44ad', markersize=4.6, capsize=2.2, lw=1.1,
                 label='Standard $H_I$ ($L=8.10\\times 10^6$)')
    ax2.errorbar(ds_plot, [sw_res[d]['pb_m'] for d in ds_plot], yerr=[sw_res[d]['pb_sd'] for d in ds_plot],
                 fmt='^-', color='#27ae60', markersize=4.2, capsize=2.0, lw=1.2,
                 label='Proposed PB-tTuple ($0/30 > L_{\\mathrm{low}}$)')
    ax2.set_xlim(0.024, 0.158)
    ax2.set_ylim(0.65, 1.03)
    ax2.set_xlabel('Amplitude $\\delta$ on stationary $P=5$, $(0.5\\pm\\delta)^2, 0.5$')
    ax2.set_ylabel('Min-entropy (bits/bit)')
    ax2.set_title('(b) Amplitude sweep & shift from $L$ to $4L$', fontsize=9.2)
    ax2.legend(loc='lower left', fontsize=6.5, frameon=True, framealpha=0.95, edgecolor='#dddddd')

    # Panel (c): Stationary P=5, 7 blind spots (both dMu > 0 and dMu < 0)
    xp = np.arange(len(bar_models))
    wb = 0.25
    ax3.bar(xp - wb, [m[1] for m in bar_models], width=wb, color='#7f8c8d', edgecolor='#444444', lw=0.6,
            label='True rate $\\bar{h}_{\\infty}^{(L)}$')
    ax3.bar(xp,      [m[2] for m in bar_models], yerr=[m[3] for m in bar_models], capsize=1.8, width=wb,
            color='#c0392b', edgecolor='#7b241c', lw=0.6, label='Standard 90B $H_I$ ($N=30$)')
    ax3.bar(xp + wb, [m[4] for m in bar_models], yerr=[m[5] for m in bar_models], capsize=1.8, width=wb,
            color='#27ae60', edgecolor='#1e8449', lw=0.6, label='Proposed PB-tTuple ($N=30$)')
    ax3.set_xticks(xp)
    ax3.set_xticklabels([m[0] for m in bar_models], fontsize=7.1)
    ax3.set_ylim(0.55, 1.13)
    ax3.set_ylabel('Min-entropy (bits/bit)')
    ax3.set_title('(c) Stationary $P \\in \\{5,7\\}$ ($\\Delta\\mu > 0$ & $\\Delta\\mu < 0$)', fontsize=9.2)
    ax3.legend(loc='upper right', ncol=2, fontsize=6.5, frameon=True, framealpha=0.95, edgecolor='#dddddd')

    for base in [os.path.join(FIG_DIR, 'fig3_null_calibration'), os.path.join(ART, 'fig3_null_calibration')]:
        fig.savefig(base + '.pdf'); fig.savefig(base + '.png', dpi=300)
    plt.close(fig)
    log("\nRegenerated 3-panel Figure 3 (PDF + 300-DPI PNG) successfully!")

if __name__ == '__main__':
    main()
