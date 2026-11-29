# -*- coding: utf-8 -*-
"""Generate the 4 V11.1 MAIN Figures calibrated to exact SN Computer Science 174mm (6.85 in) width."""
from __future__ import annotations

import csv
import json
import math
import os
import sys
from pathlib import Path
import numpy as np

BRAIN = Path(r'C:\Users\SingPC\.gemini\antigravity\brain\a8d519cd-8b60-4167-bff8-d6bb7e641f54')
V5    = BRAIN / 'scratch' / 'v5_work'
V11   = BRAIN / 'scratch' / 'v11_work'
VAULT = V11 / 'vault'
FIG_DIR = VAULT / 'stage3_freeze' / 'figures'
FIG_DIR.mkdir(parents=True, exist_ok=True)

os.environ['MPLCONFIGDIR'] = str(V11 / 'mpl_cache')
Path(os.environ['MPLCONFIGDIR']).mkdir(parents=True, exist_ok=True)

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.style.use(str(Path(__file__).resolve().parent.parent / 'assets' / 'house.mplstyle'))
plt.rcParams.update({
    'font.family': 'serif',
    'font.serif': ['Times New Roman'],
    'mathtext.fontset': 'stix',
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
    'font.size': 8.0,
    'axes.labelsize': 8.3,
    'axes.titlesize': 8.6,
    'xtick.labelsize': 7.4,
    'ytick.labelsize': 7.4,
    'legend.fontsize': 6.1,
    'legend.handlelength': 1.35,
    'legend.borderpad': 0.24,
    'legend.labelspacing': 0.20,
    'legend.columnspacing': 0.70,
    'lines.linewidth': 1.25,
    'lines.markersize': 3.8,
})

SCRIPTS_DIR = Path(r'C:\Users\SingPC\.gemini\antigravity\scratch\research-orchestrator\scripts')
sys.path.insert(0, str(SCRIPTS_DIR))
import visual_and_table_gate  # type: ignore

C_NAVY    = '#1b365d'
C_CRIMSON = '#b22222'
C_TEAL    = '#006d5b'
C_OCHRE   = '#b86b00'
C_PLUM    = '#6a3d9a'
C_SLATE   = '#4a5568'
C_LIGHT   = '#cbd5e1'


def save_both(fig: plt.Figure, stem: str) -> None:
    pdf_p = FIG_DIR / f'{stem}.pdf'
    png_p = FIG_DIR / f'{stem}.png'
    fig.savefig(str(pdf_p), format='pdf', bbox_inches='tight', pad_inches=0.06)
    plt.close(fig)
    visual_and_table_gate.rasterize_pdf_to_clean_png(pdf_p, png_p, dpi=600)
    print(f"Generated {pdf_p.name} + 600-DPI {png_p.name}")


def h_ttuple_formula(L_arr: np.ndarray, c_val: int) -> np.ndarray:
    out = np.zeros_like(L_arr, dtype=np.float64)
    z = 2.5758293035489004
    for idx, Lv in enumerate(L_arr):
        t = max(1, int(math.floor(math.log2(Lv / 17.5))))
        p_hat = (float(c_val) / float(Lv - t + 1)) ** (1.0 / float(t))
        p_u = min(1.0, p_hat + z * math.sqrt(p_hat * (1.0 - p_hat) / float(Lv - 1)))
        out[idx] = -math.log2(p_u)
    return out


def main() -> None:
    summary = json.loads((V11 / 'v11_metrics_summary.json').read_text(encoding='utf-8'))
    cb8008  = json.loads((V5 / 'all_8008_codebooks.json').read_text(encoding='utf-8'))

    # =========================================================================
    # FIGURE 1: 30-Alphabet Efficiency Ratio & Complete 8,008 Codebook Distribution
    # =========================================================================
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.85, 2.75), constrained_layout=True)

    rows30 = summary['all_30_alphabets']
    ks = np.array([r['k'] for r in rows30], dtype=np.float64)
    eff_hi   = np.array([r['hi_mean'] / r['h_true'] for r in rows30])
    eff_thm1 = np.array([min(r['h_thm1'], r['h_true']) / r['h_true'] for r in rows30])
    eff_camc = np.array([r['camc_mean'] / r['h_true'] for r in rows30])
    is_pow2  = np.array([(int(r['k']) & (int(r['k']) - 1)) == 0 for r in rows30])

    emb_rows = summary.get('table1_w4_embeddings', [])
    emb_k   = np.array([r['k'] for r in emb_rows], dtype=np.float64)
    emb_eff = np.array([r['hi_mean'] / r['h_true'] for r in emb_rows], dtype=np.float64)

    ax1.plot(ks, eff_thm1, '--', color=C_SLATE, lw=1.05, label='Theorem 1 limit')
    ax1.plot(ks[~is_pow2], eff_hi[~is_pow2], 'o', color=C_CRIMSON, ms=3.8, label='$H_I$ ($k < 2^w$, natural)')
    if len(emb_k) > 0:
        ax1.plot(emb_k, emb_eff, 'D', color=C_OCHRE, ms=4.2, label='$w=4$ LUT ($k=3,5,6$)')
    ax1.plot(ks[is_pow2], eff_hi[is_pow2], 's', color=C_NAVY, ms=4.0, label='$H_I$ ($k = 2^w$, full)')
    ax1.plot(ks, eff_camc, '^', color=C_TEAL, ms=3.3, alpha=0.85, label='Diagnostic CAMC')
    ax1.set_xscale('log', base=2)
    ax1.set_xticks([4, 8, 16, 32, 64, 128, 256])
    ax1.set_xticklabels(['4', '8', '16', '32', '64', '128', '256'])
    ax1.set_ylim(0.08, 1.06)
    ax1.set_xlabel('Alphabet size $k$ ($L = 10^6$ symbols)')
    ax1.set_ylabel('Efficiency $H / \\log_2 k$')
    ax1.set_title('(a) 30-alphabet efficiency ratio')
    ax1.legend(loc='lower right', ncol=1)

    all_wh = np.array(cb8008['all_h'], dtype=np.float64)
    bal_wh = np.array(cb8008['bal_h'], dtype=np.float64)
    bins_cb = np.linspace(1.20, 2.38, 28)
    ax2.hist(all_wh, bins=bins_cb, color=C_LIGHT, edgecolor=C_NAVY, lw=0.55, label='All $8{,}008$ subsets')
    ax2.hist(bal_wh, bins=bins_cb, color=C_TEAL, alpha=0.45, edgecolor=C_TEAL, lw=0.55, label='Balanced $P(1)=0.5$')
    for xval, lbl, col, ls in [
        (1.2167, '$\\mathcal{C}_{\\min}$', C_SLATE, ':'),
        (1.4136, 'BCD', C_CRIMSON, '--'),
        (1.9810, 'XS-3', C_TEAL, '-.'),
        (2.3451, '$\\mathcal{C}^*$', C_NAVY, '-'),
    ]:
        ax2.axvline(xval, color=col, ls=ls, lw=1.25, label=f'{lbl} ({xval:.2f})')
    ax2.set_ylim(0, 1750)
    ax2.set_xlabel('Asymptotic $4 H_{\\mathrm{Comp}}^{\\infty}(\\mathcal{C})$ (bits/symbol)')
    ax2.set_ylabel('Codebook count')
    ax2.set_title('(b) All 8,008 $(10, 4)$ codebooks')
    ax2.legend(loc='upper center', ncol=3)
    save_both(fig, 'fig1_codebook_geometry')

    # =========================================================================
    # FIGURE 2: Sample-Length Sawtooth & Lemma 1 Stopping-Count Audit (1,600 runs)
    # =========================================================================
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.85, 2.75), constrained_layout=True)

    lsw = summary['fig2_lsweep']
    Ls = np.array([r['L'] / 1e6 for r in lsw])
    tt_m  = np.array([r['tt_mean'] for r in lsw])
    tt_sd = np.array([r['tt_sd'] for r in lsw])
    pb_m  = np.array([r['pb_mean'] for r in lsw])
    pbc_m = np.array([r['pbc_mean'] for r in lsw])

    L_dense = np.linspace(0.48e6, 4.05e6, 500)
    env_hi = h_ttuple_formula(L_dense, 35)
    env_lo = h_ttuple_formula(L_dense, 69)
    ax1.fill_between(L_dense / 1e6, env_lo, env_hi, color=C_LIGHT, alpha=0.55, label='Lemma 1 $[35, 69]$')
    ax1.axhline(34.0 / 35.0, color=C_SLATE, ls=':', lw=1.05, label='Lemma 2 $34/35$')
    ax1.errorbar(Ls, tt_m, yerr=tt_sd, fmt='o-', color=C_CRIMSON, capsize=1.8, label='NIST t-Tuple')
    ax1.plot(Ls, pb_m, 's-', color=C_TEAL, label='PB-tTuple ($Q(L)$)')
    ax1.plot(Ls, pbc_m, '^--', color=C_NAVY, label='PB-Chernoff')
    ax1.set_ylim(0.892, 0.983)
    ax1.set_xlabel('Sample length $L$ ($\\times 10^6$ bits)')
    ax1.set_ylabel('Estimated min-entropy (bits/bit)')
    ax1.set_title('(a) Length sawtooth vs. phase-block')
    ax1.legend(loc='lower right', ncol=2)

    c_terms = []
    with (V5 / 'out' / 'v7_ttuple_terminal_audit.csv').open('r', encoding='utf-8') as f:
        for row in csv.DictReader(f):
            c_terms.append(int(row['c_term']))
    c_arr = np.array(c_terms, dtype=np.int32)
    bins_c = np.arange(34.5, 70.5, 2.0)
    ax2.hist(c_arr, bins=bins_c, color=C_LIGHT, edgecolor=C_NAVY, lw=0.65)
    ax2.axvline(35, color=C_CRIMSON, ls='--', lw=1.25, label='Min $C_{t^*} = 35$')
    ax2.axvline(69, color=C_OCHRE, ls='-.', lw=1.25, label='Cap $C_{t^*} = 69$')
    ax2.set_xlim(33, 72)
    ax2.set_ylim(0, 460)
    ax2.set_xlabel('Terminal count $C_{t^*}$ ($1{,}600$ uniform runs)')
    ax2.set_ylabel('Stream count')
    ax2.set_title('(b) Empirical Lemma 1 audit ($0$ violations)')
    ax2.legend(loc='upper right')
    save_both(fig, 'fig2_ttuple_sawtooth')

    # =========================================================================
    # FIGURE 3: Stationary P = 5 Amplitude Sweep (0.03..0.15) & SOTA Comparison
    # =========================================================================
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.85, 2.75), constrained_layout=True)

    sw = [r for r in summary['fig3_p5_sweep'] if r['delta'] <= 0.15]
    ds = np.array([r['delta'] for r in sw])
    u_up = np.array([r['U_up'] for r in sw])
    hi_m = np.array([r['hi_mean'] for r in sw])
    kim_m = np.array([r['kim_mean'] for r in sw])
    woo_m = np.array([r['woo6_mean'] for r in sw])
    h11_m = np.array([r['h11_mean'] for r in sw])

    ax1.plot(ds, u_up, 'k--', lw=1.2, label='True $U_{\\mathrm{up}}^{(L)}$')
    ax1.plot(ds, kim_m, 'v:', color=C_OCHRE, label='Kim-Rényi2')
    ax1.plot(ds, woo_m, 'd-.', color=C_PLUM, label='Woo-GenLRS')
    ax1.plot(ds, hi_m, 'o-', color=C_CRIMSON, label='Standard $H_I$')
    ax1.plot(ds, h11_m, 's-', color=C_TEAL, label='$H_I^{(11)}$ ($0/30$)')
    ax1.set_ylim(0.60, 1.04)
    ax1.set_xlabel('Amplitude $\\delta$ on stationary $P = 5$')
    ax1.set_ylabel('Estimated min-entropy (bits/bit)')
    ax1.set_title('(a) Periodic bias vs. SOTA estimators')
    ax1.legend(loc='lower left', ncol=2)

    r_hi  = np.array([r['hi_over_U'] / 30.0 for r in sw])
    r_kim = np.array([r['kim_over_U'] / 30.0 for r in sw])
    r_woo = np.array([r['woo6_over_U'] / 30.0 for r in sw])
    r_h11 = np.array([r['h11_over_L'] / 30.0 for r in sw])
    ax2.plot(ds, 100.0 * r_kim, 'v:', color=C_OCHRE, label='Kim $> U_{\\mathrm{up}}$')
    ax2.plot(ds, 100.0 * r_woo, 'd-.', color=C_PLUM, label='Woo $> U_{\\mathrm{up}}$')
    ax2.plot(ds, 100.0 * r_hi, 'o-', color=C_CRIMSON, label='$H_I > U_{\\mathrm{up}}$ ($L$)')
    if 'p5_4L' in summary:
        d4 = [x['delta'] for x in summary['p5_4L']]
        r4 = [100.0 * x['hi_over_U'] / 30.0 for x in summary['p5_4L']]
        ax2.plot(d4, r4, 'D--', color=C_NAVY, ms=4.2, label='$H_I > U_{\\mathrm{up}}$ ($4L$)')
    ax2.plot(ds, 100.0 * r_h11, 's-', color=C_TEAL, label='$H_I^{(11)} > L_{\\mathrm{low}}$')
    ax2.set_ylim(-5, 106)
    ax2.set_xlabel('Amplitude $\\delta$ on stationary $P = 5$')
    ax2.set_ylabel('Exceedance rate (%)')
    ax2.set_title('(b) Exceedance rate ($N = 30$)')
    ax2.legend(loc='center right')
    save_both(fig, 'fig3_periodic_amplitude_sweep')

    # =========================================================================
    # FIGURE 4: Real Hardware Spartan-6 FPGA TRNG Per-Window Estimator Profiles
    # =========================================================================
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.85, 2.75), constrained_layout=True)

    w_idx = np.arange(5)
    gold = summary['table5_fpga_windows']['gold']
    atk  = summary['table5_fpga_windows']['atk']

    ax1.plot(w_idx, [r['pb_ql'] for r in gold], '^-', color=C_TEAL, label='PB-tTuple ($Q(L)$)')
    ax1.plot(w_idx, [r['pb_ch'] for r in gold], 'v--', color=C_NAVY, label='PB-Chernoff')
    ax1.plot(w_idx, [r['woo6'] for r in gold], 'd-.', color=C_PLUM, label='Woo-GenLRS')
    ax1.plot(w_idx, [r['h_assessed'] for r in gold], 'o-', color=C_CRIMSON, label='$H_I = H_I^{(11)}$')
    ax1.plot(w_idx, [r['kim'] for r in gold], 's:', color=C_OCHRE, label='Kim-Rényi2')
    ax1.set_xticks(w_idx)
    ax1.set_xticklabels([f'W{i}' for i in range(5)])
    ax1.set_ylim(0.68, 1.07)
    ax1.set_xlabel('Spartan-6 trace window ($2.03\\times 10^6$ bits)')
    ax1.set_ylabel('Min-entropy (bits/bit)')
    ax1.set_title('(a) Golden FPGA trace (normal)')
    ax1.legend(loc='upper center', ncol=3)

    ax2.plot(w_idx, [r['woo6'] for r in atk], 'd-.', color=C_PLUM, label='Woo-GenLRS')
    ax2.plot(w_idx, [r['kim'] for r in atk], 's:', color=C_OCHRE, label='Kim-Rényi2')
    ax2.plot(w_idx, [r['pb_ql'] for r in atk], '^-', color=C_TEAL, label='PB-tTuple / Chernoff')
    ax2.plot(w_idx, [r['h_assessed'] for r in atk], 'o-', color=C_CRIMSON, label='$H_I = H_I^{(11)}$')
    ax2.set_xticks(w_idx)
    ax2.set_xticklabels([f'W{i}' for i in range(5)])
    ax2.set_ylim(0.13, 0.45)
    ax2.set_xlabel('Spartan-6 trace window ($2.03\\times 10^6$ bits)')
    ax2.set_ylabel('Min-entropy (bits/bit)')
    ax2.set_title('(b) Attacked FPGA trace (clock inj.)')
    ax2.legend(loc='upper center', ncol=2)
    save_both(fig, 'fig4_fpga_window_profiles')


if __name__ == '__main__':
    main()
