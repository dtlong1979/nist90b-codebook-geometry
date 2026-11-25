# -*- coding: utf-8 -*-
import json, math, os, sys
import numpy as np

WORK = os.environ.get('NIST90B_WORK', '.')
ART  = os.environ.get('NIST90B_OUT', '.')
OUT  = os.path.join(WORK, 'out')
FIG_DIR = os.path.join(WORK, 'figures')
os.environ['MPLCONFIGDIR'] = os.path.join(WORK, 'mpl_cache')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({
    'font.family': 'serif', 'font.serif': ['Times New Roman', 'DejaVu Serif'],
    'mathtext.fontset': 'stix', 'font.size': 9.2, 'axes.labelsize': 9.6,
    'axes.titlesize': 9.5, 'xtick.labelsize': 8.1, 'ytick.labelsize': 8.5,
    'legend.fontsize': 7.1, 'axes.linewidth': 0.8, 'pdf.fonttype': 42, 'ps.fonttype': 42,
})

sys.path.insert(0, WORK)
from analyze_and_plot_v5 import parse_nist_json, compute_all_8008_w4_codebooks
from analyze_and_plot_v7 import load_eval_csv

TH = json.load(open(os.path.join(WORK, 'v5_theory.json'), encoding='utf-8'))
cb8008 = json.load(open(os.path.join(WORK, 'all_8008_codebooks.json'), encoding='utf-8')) if os.path.exists(os.path.join(WORK, 'all_8008_codebooks.json')) else compute_all_8008_w4_codebooks(TH)
ev = {**load_eval_csv(os.path.join(OUT, 'all_v5_eval.csv')), **load_eval_csv(os.path.join(OUT, 'all_v6_eval.csv')), **load_eval_csv(os.path.join(OUT, 'all_v7_eval.csv'))}

ks_30 = [3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 16, 17, 24, 31, 32,
         33, 37, 48, 63, 64, 65, 96, 127, 128, 129, 160, 192, 240, 255, 256]
ksweep_stats = {}
for k in ks_30:
    ni_hass, camc_hi = [], []
    for s in range(10):
        tag = f"ksweep_k{k}_s{s}"
        jd = parse_nist_json(os.path.join(OUT, 'json_ni', f'{tag}.json'))
        ni_hass.append(jd['h_assessed'])
        camc_hi.append(min(jd['h_orig'], ev[tag]['h_camc_sym']))
    cap = math.log2(k)
    ksweep_stats[k] = {
        'loss_std_m': (1.0 - float(np.mean(ni_hass)) / cap) * 100.0,
        'loss_std_sd': (float(np.std(ni_hass, ddof=1)) / cap) * 100.0,
        'loss_camc_m': (1.0 - float(np.mean(camc_hi)) / cap) * 100.0,
        'loss_camc_sd': (float(np.std(camc_hi, ddof=1)) / cap) * 100.0,
    }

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
print("Regenerated fig1_encoding_penalty with 'shortfall' legend successfully!")
