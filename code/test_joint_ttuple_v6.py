# -*- coding: utf-8 -*-
import os, json, math
import numpy as np
from scipy.stats import poisson

WORK = os.environ.get('NIST90B_WORK', '.')
OLD_NIST = os.path.join(os.environ.get('NIST90B_ROOT', '.'), 'reports\\90b_v3_nist')
OUT = os.path.join(WORK, 'out')

from analyze_and_plot_v5 import parse_nist_json, polya_aeppli_cdf, word_theta_classes

# Precompute s_bin(n) = P(max(B, n-B) <= 34) for B ~ Binomial(n, 0.5), n = 0..75
s_bin = np.zeros(76, dtype=np.float64)
for n in range(76):
    if n <= 34:
        s_bin[n] = 1.0
    elif n <= 68:
        lo, hi = n - 34, 34
        s_bin[n] = sum(math.comb(n, j) for j in range(lo, hi + 1)) * (0.5 ** n)
    else:
        s_bin[n] = 0.0

def pa_pmf(c_max, lam_clump, theta):
    cdf = polya_aeppli_cdf(c_max, lam_clump, theta)
    pmf = np.empty_like(cdf)
    pmf[0] = cdf[0]
    pmf[1:] = np.diff(cdf)
    return np.maximum(pmf, 0.0)

def joint_g_clump0(c_max, lam_t, theta):
    """Exact joint g_u(c) = P(N <= c, K <= 34, N - K <= 34) for 0^t and 1^t under PA(lam_clump, theta)!"""
    lam_c = lam_t * (1.0 - theta)
    # Alternatively, use exact clump mean 2 (theta_exact = 0.5) vs Go-Odlyzko theta_w = 1 - 1/A_w(1/2)!
    jpmf = np.zeros(c_max + 1, dtype=np.float64)
    jpmf[0] = math.exp(-lam_c)
    # Precompute log factorials up to c_max
    lgf = np.array([math.lgamma(i + 1) for i in range(c_max + 1)])
    for n in range(1, min(c_max, 68) + 1):
        k_lo = max(1, n - 34)
        k_hi = min(n, 34)
        tot = 0.0
        for k in range(k_lo, k_hi + 1):
            # e^{-lam_c} lam_c^k / k! * C(n-1, k-1) * (1-theta)^k * theta^{n-k}
            lp = -lam_c + k * math.log(lam_c * (1.0 - theta)) + (n - k) * math.log(theta) \
                 + lgf[n - 1] - lgf[k] - lgf[k - 1] - lgf[n - k]
            tot += math.exp(lp)
        jpmf[n] = tot
    return np.cumsum(jpmf)

def joint_ttuple_curve(L_grid, use_polya=True, exact_clump_01=True):
    ZALPHA = 2.5758293035489008
    means, sds, q05s, q95s, stop_info = [], [], [], [], []
    cmax = 70
    for Lv in L_grid:
        G_cdfs = {}
        P_le34 = {}
        for tv in range(13, 21):
            lam = (Lv - tv + 1.0) / (2 ** tv)
            if lam > 105.0:
                G_cdfs[tv] = np.zeros(cmax + 1)
                P_le34[tv] = 0.0
                continue
            if not use_polya:
                pmf = poisson.pmf(np.arange(cmax + 1), lam)
                g_single = np.cumsum(pmf * s_bin[:cmax + 1])
                G_cdfs[tv] = np.exp((2 ** tv) * np.log(np.maximum(g_single, 1e-300)))
                P_le34[tv] = float(G_cdfs[tv][34])
            else:
                cls = word_theta_classes(tv)
                log_G = np.zeros(cmax + 1, dtype=np.float64)
                for th, cnt in cls:
                    if th == 0.0:
                        pmf = poisson.pmf(np.arange(cmax + 1), lam)
                        g_u = np.cumsum(pmf * s_bin[:cmax + 1])
                    elif cnt == 2 and th > 0.45 and exact_clump_01:
                        # Two constant words 0^t, 1^t: exact geometric clump parameter theta = 0.5 (mean clump size = 2)!
                        g_u = joint_g_clump0(cmax, lam, 0.5)
                    else:
                        pmf = pa_pmf(cmax, lam * (1.0 - th), th)
                        g_u = np.cumsum(pmf * s_bin[:cmax + 1])
                    log_G += cnt * np.log(np.maximum(g_u, 1e-300))
                G_cdfs[tv] = np.exp(log_G)
                P_le34[tv] = float(G_cdfs[tv][34])

        vals, probs = [], []
        t_probs = {}
        for tv in range(14, 20):
            # Notice G_cdfs[tv][68] approximates P(C_{t+1} <= 34), OR we can check consistency with P_le34[tv+1]!
            G_t = G_cdfs[tv]
            mass_t = float(G_t[68] - G_t[34])
            t_probs[tv] = mass_t
            if mass_t < 1e-7:
                continue
            for cv in range(35, 69):
                pc = max(0.0, float(G_t[cv] - G_t[cv - 1]))
                if pc > 1e-9:
                    pm = (cv / (Lv - tv + 1.0)) ** (1.0 / tv)
                    pu = min(1.0, pm + ZALPHA * math.sqrt(pm * (1.0 - pm) / (Lv - 1.0)))
                    vals.append(-math.log2(pu))
                    probs.append(pc)
        probs = np.array(probs)
        tot_p = float(probs.sum())
        probs /= tot_p
        vals = np.array(vals)
        ord_i = np.argsort(vals)
        vs, ps = vals[ord_i], probs[ord_i]
        cs = np.cumsum(ps)
        mn = float(np.sum(vs * ps))
        sd = float(math.sqrt(max(0.0, np.sum(((vs - mn) ** 2) * ps))))
        means.append(mn)
        sds.append(sd)
        q05s.append(float(vs[np.searchsorted(cs, 0.05)]))
        q95s.append(float(vs[min(len(vs) - 1, np.searchsorted(cs, 0.95))]))
        stop_info.append((tot_p, {k: round(v / tot_p, 4) for k, v in t_probs.items() if v > 1e-4}))
    return np.array(means), np.array(sds), np.array(q05s), np.array(q95s), stop_info

L_12 = [500000, 700000, 900000, 1000000, 1200000, 1500000,
        1800000, 2025216, 2500000, 3000000, 3600000, 4000000]

jm, jsd, jq05, jq95, sinfo = joint_ttuple_curve(L_12, use_polya=True, exact_clump_01=True)
pm, psd, _, _, _ = joint_ttuple_curve(L_12, use_polya=False)

errs_j = []
for i, Lv in enumerate(L_12):
    nist_tt = []
    for s in range(20):
        jp = os.path.join(OLD_NIST, 'json_lsweep', f'L_{Lv}_s_{s}.json') if s < 5 else os.path.join(OUT, 'json_ni', f'lsweep_L{Lv}_s{s}.json')
        nist_tt.append(parse_nist_json(jp)['orig']['t-Tuple'])
    em = float(np.mean(nist_tt))
    esd = float(np.std(nist_tt, ddof=1))
    errs_j.append(abs(em - jm[i]))
    print(f"L={Lv:7d} | Emp={em:.5f}+/-{esd:.5f} | JointPA={jm[i]:.5f}+/-{jsd[i]:.5f} [{jq05[i]:.4f},{jq95[i]:.4f}] | JointPois={pm[i]:.5f} | sumP={sinfo[i][0]:.4f} stops={sinfo[i][1]}")
print(f"Mean |Emp - JointPA| across 12 lengths = {np.mean(errs_j):.5f} bits/bit!")
