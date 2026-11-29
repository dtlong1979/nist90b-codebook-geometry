# -*- coding: utf-8 -*-
"""Complete V11.1 Deterministic Statistical, SOTA Reproduction & Extension Aggregator."""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Any
import numpy as np
from scipy.stats import beta, ks_2samp

BRAIN = Path(r'C:\Users\SingPC\.gemini\antigravity\brain\a8d519cd-8b60-4167-bff8-d6bb7e641f54')
V3    = BRAIN / 'scratch' / 'v3_work'
V5    = BRAIN / 'scratch' / 'v5_work'
V11   = BRAIN / 'scratch' / 'v11_work'
OUT5  = V5 / 'out'
OUT11 = V11 / 'out'

ALL_SHORTS = ['MCV', 'Collision', 'Markov', 'Compression', 't-Tuple',
              'LRS', 'MultiMCW', 'Lag', 'MultiMMC', 'LZ78Y']


def parse_nist_json(fpath: Path) -> dict[str, Any] | None:
    if not fpath.exists():
        return None
    d = json.loads(fpath.read_text(encoding='utf-8'))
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
            orig[short] = float(tc[ko])
        if kb in tc:
            bs[short] = float(tc[kb])
    ov = tc_map.get('Overall', {})
    return {
        'word_size': int(ov.get('dataWordSize', 1)),
        'h_assessed': float(ov['hAssessed']),
        'h_orig': float(ov['hOriginal']) if 'hOriginal' in ov else None,
        'h_bs': float(ov['hBitstring']) if 'hBitstring' in ov else None,
        'orig': orig,
        'bs': bs,
    }


def find_nist_json(tag: str) -> dict[str, Any]:
    for cand in [
        OUT11 / 'json_ni' / f'{tag}.json',
        OUT5 / 'json_ni' / f'{tag}.json',
        OUT5 / 'v6_json_ni' / f'{tag}.json',
        OUT5 / 'v7_json_ni' / f'{tag}.json',
        OUT5 / 'v8_json_ni' / f'{tag}.json',
        OUT5 / 'xsmb' / f'{tag}_ni.json',
    ]:
        if cand.exists():
            res = parse_nist_json(cand)
            if res is not None:
                return res
    if tag.startswith('mc500_s'):
        s = int(tag.split('_s')[1])
        cand = V3 / 'json_mc100' / f'seed_{s}.json'
        if cand.exists():
            return parse_nist_json(cand)  # type: ignore
    if tag.startswith('lsweep_L'):
        parts = tag.split('_')
        Lv = parts[1][1:]
        s = int(parts[2][1:])
        cand = V3 / 'json_lsweep' / f'L_{Lv}_s_{s}.json'
        if cand.exists():
            return parse_nist_json(cand)  # type: ignore
    if tag.startswith('def_'):
        cand_direct = V3 / 'v4_addendum' / 'defects' / f'{tag[4:]}.json'
        if cand_direct.exists():
            return parse_nist_json(cand_direct)  # type: ignore
    raise FileNotFoundError(f"Missing NIST JSON for tag: {tag}")


def load_v11_csv(fpath: Path) -> dict[str, dict[str, Any]]:
    out = {}
    with fpath.open('r', encoding='utf-8') as f:
        for row in csv.DictReader(f):
            d: dict[str, Any] = {'tag': row['tag']}
            for ik in ('L', 'w', 'k_decl', 'k_obs', 't_pb_sym', 't_pb_bit', 't_pbc_sym', 't_pbc_bit'):
                d[ik] = int(row[ik])
            for fk in ('h_std_bs', 'h_camc_sym', 'h_kim_bs', 'woo_sym_a2', 'woo_sym_a6',
                       'woo_bit_a2', 'woo_bit_a6', 'pb_sym', 'pb_bit', 'pbc_sym', 'pbc_bit'):
                d[fk] = float(row[fk])
            out[row['tag']] = d
    return out


def load_r2_csv(fpath: Path) -> dict[str, dict[str, Any]]:
    out = {}
    with fpath.open('r', encoding='utf-8') as f:
        for row in csv.DictReader(f):
            d: dict[str, Any] = {'tag': row['tag']}
            for k, v in row.items():
                if k == 'tag':
                    continue
                if '.' in v:
                    d[k] = float(v)
                else:
                    d[k] = int(v)
            # Map unified non-sequential (i<=18) PB-tTuple / PB-Chernoff onto standard keys
            d['pb_sym']    = d['pb_ns_sym']
            d['t_pb_sym']  = d['t_pb_ns_sym']
            d['pb_bit']    = d['pb_ns_bit']
            d['t_pb_bit']  = d['t_pb_ns_bit']
            d['pbc_sym']   = d['pbc_ns_sym']
            d['t_pbc_sym'] = d['t_pbc_ns_sym']
            d['pbc_bit']   = d['pbc_ns_bit']
            d['t_pbc_bit'] = d['t_pbc_ns_bit']
            out[row['tag']] = d
    return out


def h11_val(jd: dict[str, Any], ev_row: dict[str, Any], mode: str = 'ql') -> float:
    w = jd['word_size']
    hi = jd['h_assessed']
    pbs = ev_row['pb_sym'] if mode == 'ql' else ev_row['pbc_sym']
    pbb = ev_row['pb_bit'] if mode == 'ql' else ev_row['pbc_bit']
    cands = [hi]
    if pbs > 0:
        cands.append(pbs)
    if pbb > 0:
        cands.append(w * pbb)
    return float(min(cands))


def woo_dual_val(jd: dict[str, Any], ev_row: dict[str, Any], alpha: int = 6) -> float:
    w = jd['word_size']
    ws = ev_row['woo_sym_a6'] if alpha == 6 else ev_row['woo_sym_a2']
    wb = ev_row['woo_bit_a6'] if alpha == 6 else ev_row['woo_bit_a2']
    return float(min(ws, w * wb)) if w > 1 else float(wb)


def finite_periodic_bounds(pv: list[float], L: int) -> tuple[float, float, float]:
    P = len(pv)
    q, rem = divmod(L, P)
    per_slot = [-math.log2(max(p, 1.0 - p)) for p in pv]
    h_u = [q * sum(per_slot) + sum(per_slot[(u + r) % P] for r in range(rem)) for u in range(P)]
    L_low = min(h_u) / L
    U_up  = (min(h_u) + math.log2(P)) / L
    h_rate = sum(per_slot) / P
    return h_rate, L_low, U_up


def main() -> None:
    theory = json.loads((V5 / 'v5_theory.json').read_text(encoding='utf-8'))
    ev11 = load_v11_csv(OUT11 / 'all_v11_eval.csv')
    ev_r2 = load_r2_csv(OUT11 / 'all_v11_r2_eval.csv')
    # Overlay unified non-sequential R2 evaluations onto ev11
    ev = {**ev11, **ev_r2}

    sota_repro = json.loads((OUT11 / 'sota_repro_and_bench.json').read_text(encoding='utf-8'))
    lines: list[str] = ["# V11.1 Complete Quantitative, SOTA Reproduction & Extension Report\n"]
    summary: dict[str, Any] = {'sota_repro_and_bench': sota_repro}

    def log(s: str = "") -> None:
        print(s)
        lines.append(s)

    # =========================================================================
    # TABLE 1: Selected Non-Power-of-Two Alphabets + w=4 Width-Widening Embeddings
    # =========================================================================
    log("## TABLE 1: Multi-Bit Alphabet Alignment Shortfall & w=4 Embeddings (L = 1,000,000, M = 10)")
    t1_ks = [3, 4, 5, 6, 8, 10, 12, 16, 17, 32, 64, 127, 128, 255, 256]
    t1_rows = []
    full30_rows = []
    KS_30 = [3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 16, 17, 24, 31, 32,
             33, 37, 48, 63, 64, 65, 96, 127, 128, 129, 160, 192, 240, 255, 256]
    for k in KS_30:
        info = theory['natural_k'][str(k)]
        w = info['w']
        h_true = math.log2(k)
        h_thm1 = info['w_hbs_inf']
        his, horigs, hbss, kims, woos, camcs, h11s = [], [], [], [], [], [], []
        for s in range(10):
            tag = f"ksweep_k{k}_s{s}"
            jd = find_nist_json(tag)
            er = ev[tag]
            his.append(jd['h_assessed'])
            horigs.append(jd['h_orig'])
            hbss.append(w * jd['h_bs'] if jd['h_bs'] is not None else jd['h_assessed'])
            kims.append(w * er['h_kim_bs'])
            woos.append(woo_dual_val(jd, er, 6))
            camcs.append(er['h_camc_sym'])
            h11s.append(h11_val(jd, er, 'ql'))
        rec = {
            'k': k, 'w': w, 'w_div_6': (6 % w == 0),
            'h_true': round(h_true, 4),
            'meff': round(info['m_eff'], 2),
            'h_thm1': round(h_thm1, 4),
            'hi_mean': round(float(np.mean(his)), 4),
            'hi_sd': round(float(np.std(his, ddof=1)), 4),
            'horig_mean': round(float(np.mean(horigs)), 4),
            'whbs_mean': round(float(np.mean(hbss)), 4),
            'shortfall_pct': round(100.0 * (float(np.mean(his)) - h_true) / h_true, 1),
            'w_kim_mean': round(float(np.mean(kims)), 4),
            'woo6_dual_mean': round(float(np.mean(woos)), 4),
            'camc_mean': round(float(np.mean(camcs)), 4),
            'h11_mean': round(float(np.mean(h11s)), 4),
        }
        full30_rows.append(rec)
        if k in t1_ks:
            t1_rows.append(rec)
            log(f"  k={k:3d} (w={w}): log2={rec['h_true']:.4f} | Thm1={rec['h_thm1']:.4f} | HI={rec['hi_mean']:.4f}+/-{rec['hi_sd']:.4f} ({rec['shortfall_pct']:+.1f}%)")

    # Width-widened w=4 balanced embeddings for k in {3, 5, 6}:
    emb_specs = [
        (3, 0.7053, '{1,6,11}', 0.4601),
        (5, 1.0878, '{1,4,9,11,14}', 0.6488),
        (6, 1.2850, '{3,4,6,9,11,12}', 0.8848),
    ]
    emb_rows = []
    for k, thm1_v, cw_s, base_hi in emb_specs:
        h_true = math.log2(k)
        his, hos, kims, woos, camcs = [], [], [], [], []
        for s in range(10):
            tag = f"r2_emb_k{k}_w4_s{s}"
            jd = find_nist_json(tag)
            er = ev[tag]
            his.append(jd['h_assessed'])
            hos.append(jd['h_orig'])
            kims.append(4.0 * er['h_kim_bs'])
            woos.append(woo_dual_val(jd, er, 6))
            camcs.append(er['h_camc_sym'])
        hi_m = float(np.mean(his))
        rec_e = {
            'k': k, 'w': 4, 'cw': cw_s,
            'h_true': round(h_true, 4),
            'h_thm1': round(thm1_v, 4),
            'hi_mean': round(hi_m, 4),
            'hi_sd': round(float(np.std(his, ddof=1)), 4),
            'horig_mean': round(float(np.mean(hos)), 4),
            'shortfall_pct': round(100.0 * (hi_m - h_true) / h_true, 1),
            'gain_over_wmin_pct': round(100.0 * (hi_m - base_hi) / base_hi, 1),
            'w_kim_mean': round(float(np.mean(kims)), 4),
            'woo6_dual_mean': round(float(np.mean(woos)), 4),
            'camc_mean': round(float(np.mean(camcs)), 4),
        }
        emb_rows.append(rec_e)
        log(f"  Embed k={k} -> w=4 {cw_s}: Thm1={rec_e['h_thm1']:.4f} | HI={rec_e['hi_mean']:.4f}+/-{rec_e['hi_sd']:.4f} (gain=+{rec_e['gain_over_wmin_pct']:.1f}%)")
    summary['table1_selected'] = t1_rows
    summary['table1_w4_embeddings'] = emb_rows
    summary['all_30_alphabets'] = full30_rows

    # =========================================================================
    # TABLE 2: (10, 4) Codebooks + Scope/FIFO Replay
    # =========================================================================
    t2_cb = []
    for cb in ('min', 'nat', 'aiken', 'gray', 'xs3', 'opt'):
        cinfo = theory['codebooks_k10_w4'][cb]
        his, kims, woos, camcs, h11s = [], [], [], [], []
        for s in range(20):
            tag = f"cb10_{cb}_s{s}"
            jd = find_nist_json(tag)
            er = ev[tag]
            his.append(jd['h_assessed'])
            kims.append(4.0 * er['h_kim_bs'])
            woos.append(woo_dual_val(jd, er, 6))
            camcs.append(er['h_camc_sym'])
            h11s.append(h11_val(jd, er, 'ql'))
        t2_cb.append({
            'cb': cb,
            'meff': round(cinfo['m_eff'], 2),
            'p_one': round(sum(bin(x).count('1') for x in cinfo['cw']) / 40.0, 4),
            'h_thm1': round(cinfo['w_hbs_inf'], 4),
            'hi_mean': round(float(np.mean(his)), 4),
            'hi_sd': round(float(np.std(his, ddof=1)), 4),
            'w_kim_mean': round(float(np.mean(kims)), 4),
            'woo6_dual_mean': round(float(np.mean(woos)), 4),
            'camc_mean': round(float(np.mean(camcs)), 4),
            'camc_sd': round(float(np.std(camcs, ddof=1)), 4),
            'h11_mean': round(float(np.mean(h11s)), 4),
        })

    t2_scope = []
    scope_specs = [
        ('Biased IID (p3=p7=0.15, nat)', 20, lambda s: f"camc6_iid37_nat_s{s:02d}", -math.log2(0.15)),
        ('Markov-1 symbol (q=0.25, nat)', 10, lambda s: f"camcdef_sym_markov25_s{s}", 2.0000),
        ('Stuck-at-0 LSB fault (nat)',    10, lambda s: f"camcdef_stuck_b0_s{s}",     math.log2(5.0)),
        ('FIFO replay b=1 (4-bit, nat)',  10, lambda s: f"fifo_b1_nat_s{s:02d}",      (math.log2(10.0) + math.log2(6.0)) / 2.0),
        ('FIFO replay b=1 (4-bit, xs3)',  10, lambda s: f"fifo_b1_xs3_s{s:02d}",      (math.log2(10.0) + math.log2(6.0)) / 2.0),
        ('FIFO replay b=2 (8-bit, nat)',  10, lambda s: f"fifo_b2_nat_s{s:02d}",      (2.0 * math.log2(10.0) + math.log2(6.0)) / 4.0),
        ('FIFO replay b=2 (8-bit, xs3)',  10, lambda s: f"fifo_b2_xs3_s{s:02d}",      (2.0 * math.log2(10.0) + math.log2(6.0)) / 4.0),
        ('FIFO replay b=3 (12-bit, nat)', 10, lambda s: f"camc6_fifo_j6_nat_s{s:02d}", (3.0 * math.log2(10.0) + math.log2(6.0)) / 6.0),
        ('FIFO replay b=3 (12-bit, xs3)', 10, lambda s: f"camc6_fifo_j6_xs3_s{s:02d}", (3.0 * math.log2(10.0) + math.log2(6.0)) / 6.0),
    ]
    for label, n_s, tag_fn, h_ub in scope_specs:
        his, horigs, camcs, kims, woos, min_camc = [], [], [], [], [], []
        for s in range(n_s):
            tag = tag_fn(s)
            jd = find_nist_json(tag)
            er = ev[tag]
            his.append(jd['h_assessed'])
            horigs.append(jd['h_orig'])
            camcs.append(er['h_camc_sym'])
            kims.append(4.0 * er['h_kim_bs'])
            woos.append(woo_dual_val(jd, er, 6))
            min_camc.append(min(jd['h_orig'], er['h_camc_sym']))
        t2_scope.append({
            'label': label, 'n': n_s, 'h_true_ub': round(h_ub, 4),
            'hi_mean': round(float(np.mean(his)), 4),
            'horig_mean': round(float(np.mean(horigs)), 4),
            'camc_mean': round(float(np.mean(camcs)), 4),
            'min_horig_camc_mean': round(float(np.mean(min_camc)), 4),
            'w_kim_mean': round(float(np.mean(kims)), 4),
            'woo6_dual_mean': round(float(np.mean(woos)), 4),
            'horig_over_ub': int(np.sum(np.array(horigs) > h_ub)),
            'camc_over_ub': int(np.sum(np.array(camcs) > h_ub)),
        })
    summary['table2_codebooks'] = t2_cb
    summary['table2_scope_fifo'] = t2_scope

    # =========================================================================
    # TABLE 3: Uniform Null Benchmark (M_cal=500, M_hold=500, M_OS=100)
    # =========================================================================
    pb_cal_map = {}
    with (OUT5 / 'v6_mc500_pb.csv').open('r', encoding='utf-8') as f:
        for r in csv.DictReader(f):
            pb_cal_map[int(r['tag'].split('_s')[1])] = float(r['h_pb_bit'])

    cal_hi, cal_tt, cal_pb, cal_h11 = [], [], [], []
    for s in range(500):
        jd = find_nist_json(f"mc500_s{s}")
        cal_hi.append(jd['h_assessed'])
        cal_tt.append(jd['orig']['t-Tuple'])
        pbv = pb_cal_map[s]
        cal_pb.append(pbv)
        cal_h11.append(min(jd['h_assessed'], pbv))

    hold_hi, hold_tt, hold_lrs, hold_comp = [], [], [], []
    hold_kim, hold_woo2, hold_woo6, hold_pb, hold_pbc, hold_h11, hold_h11c = [], [], [], [], [], [], []
    for s in range(1000, 1500):
        tag = f"holdout_s{s:04d}"
        jd = find_nist_json(tag)
        er = ev[tag]
        hold_hi.append(jd['h_assessed'])
        hold_tt.append(jd['orig']['t-Tuple'])
        hold_lrs.append(jd['orig']['LRS'])
        hold_comp.append(jd['orig']['Compression'])
        hold_kim.append(er['h_kim_bs'])
        hold_woo2.append(er['woo_bit_a2'])
        hold_woo6.append(er['woo_bit_a6'])
        hold_pb.append(er['pb_bit'])
        hold_pbc.append(er['pbc_bit'])
        hold_h11.append(min(jd['h_assessed'], er['pb_bit']))
        hold_h11c.append(min(jd['h_assessed'], er['pbc_bit']))

    os_hi, os_tt, os_lrs, os_comp = [], [], [], []
    os_kim, os_woo2, os_woo6, os_pb, os_pbc, os_h11, os_h11c = [], [], [], [], [], [], []
    for idx in range(100):
        jd = parse_nist_json(OUT5 / 'v7_json_ni' / f'osrng7_s{idx:03d}.json')
        assert jd is not None
        er = ev[f'osrng_packed_s{idx:03d}']
        os_hi.append(jd['h_assessed'])
        os_tt.append(jd['orig']['t-Tuple'])
        os_lrs.append(jd['orig']['LRS'])
        os_comp.append(jd['orig']['Compression'])
        os_kim.append(er['h_kim_bs'])
        os_woo2.append(er['woo_bit_a2'])
        os_woo6.append(er['woo_bit_a6'])
        os_pb.append(er['pb_bit'])
        os_pbc.append(er['pbc_bit'])
        os_h11.append(min(jd['h_assessed'], er['pb_bit']))
        os_h11c.append(min(jd['h_assessed'], er['pbc_bit']))

    def stat_blk(arr: list[float]) -> dict[str, float]:
        a = np.array(arr, dtype=np.float64)
        return {
            'mean': round(float(np.mean(a)), 4),
            'sd': round(float(np.std(a, ddof=1)), 4),
            'p05': round(float(np.quantile(a, 0.05)), 4),
            'min': round(float(np.min(a)), 4),
            'max': round(float(np.max(a)), 4),
        }

    ks_hold_hi = ks_2samp(cal_hi, hold_hi)
    ks_os_hi   = ks_2samp(cal_hi, os_hi)
    summary['table3_null'] = {
        'cal_500': {'H_I': stat_blk(cal_hi), 'tTuple': stat_blk(cal_tt), 'PB_tTuple': stat_blk(cal_pb), 'H_I_11': stat_blk(cal_h11)},
        'hold_500': {
            'H_I': stat_blk(hold_hi), 'Compression': stat_blk(hold_comp), 'tTuple': stat_blk(hold_tt), 'LRS': stat_blk(hold_lrs),
            'Kim_Renyi2': stat_blk(hold_kim), 'Woo_GenLRS_a2': stat_blk(hold_woo2), 'Woo_GenLRS_a6': stat_blk(hold_woo6),
            'PB_tTuple': stat_blk(hold_pb), 'PB_Chernoff': stat_blk(hold_pbc),
            'H_I_11_QL': stat_blk(hold_h11), 'H_I_11_Chernoff': stat_blk(hold_h11c),
            'n_PB_binds_below_HI': int(np.sum(np.array(hold_pb) < np.array(hold_hi))),
            'n_PBC_binds_below_HI': int(np.sum(np.array(hold_pbc) < np.array(hold_hi))),
        },
        'os_100': {
            'H_I': stat_blk(os_hi), 'Compression': stat_blk(os_comp), 'tTuple': stat_blk(os_tt), 'LRS': stat_blk(os_lrs),
            'Kim_Renyi2': stat_blk(os_kim), 'Woo_GenLRS_a2': stat_blk(os_woo2), 'Woo_GenLRS_a6': stat_blk(os_woo6),
            'PB_tTuple': stat_blk(os_pb), 'PB_Chernoff': stat_blk(os_pbc),
            'H_I_11_QL': stat_blk(os_h11), 'H_I_11_Chernoff': stat_blk(os_h11c),
            'n_PB_binds_below_HI': int(np.sum(np.array(os_pb) < np.array(os_hi))),
            'n_PBC_binds_below_HI': int(np.sum(np.array(os_pbc) < np.array(os_hi))),
        },
        'ks_cal_vs_hold_p': round(float(ks_hold_hi.pvalue), 4),
        'ks_cal_vs_os_p': round(float(ks_os_hi.pvalue), 4),
    }

    # =========================================================================
    # TABLE 4: Stationary Periodic Blind Spots + Horizon P=11, 13, 17 (28 regimes)
    # =========================================================================
    log("\n## TABLE 4: Defective, Drift, Stationary Periodic & Horizon Benchmark (28 Regimes)")
    pv11_06 = [0.56 if (r % 2 == 0 and r < 10) else (0.44 if r < 10 else 0.50) for r in range(11)]
    pv11_10 = [0.60 if (r % 2 == 0 and r < 10) else (0.40 if r < 10 else 0.50) for r in range(11)]
    pv11_15 = [0.65 if (r % 2 == 0 and r < 10) else (0.35 if r < 10 else 0.50) for r in range(11)]
    pv13_06 = [0.56 if (r % 2 == 0 and r < 12) else (0.44 if r < 12 else 0.50) for r in range(13)]
    pv13_10 = [0.60 if (r % 2 == 0 and r < 12) else (0.40 if r < 12 else 0.50) for r in range(13)]
    pv13_15 = [0.65 if (r % 2 == 0 and r < 12) else (0.35 if r < 12 else 0.50) for r in range(13)]
    pv17_15 = [0.65 if (r % 2 == 0 and r < 16) else (0.35 if r < 16 else 0.50) for r in range(17)]

    t4_specs = [
        ('Bernoulli p=0.505',      30, lambda s: f"def_bern_505_s{s}",  -math.log2(0.505), -math.log2(0.505), 1),
        ('Bernoulli p=0.520',      30, lambda s: f"def_bern_520_s{s}",  -math.log2(0.520), -math.log2(0.520), 1),
        ('Markov-1 q=0.520',       30, lambda s: f"def_markov_520_s{s}", -math.log2(0.520), -math.log2(0.520), 1),
        ('Linear drift eps=0.020', 30, lambda s: f"def_drift_020_s{s}",  0.9854, 0.9854, 1),
        ('Linear drift eps=0.050', 30, lambda s: f"def_drift_050_s{s}",  0.9629, 0.9629, 1),
        ('Period-3 (0.56,0.44,0.50)', 30, lambda s: f"def_zslot3_060_s{s}", *finite_periodic_bounds([0.56,0.44,0.50], 2025216)[1:], 1),
        ('Stat. P=5 d=0.04 (L=2.03M)', 30, lambda s: f"def8_stat_p5_2p04_s{s:02d}", *finite_periodic_bounds([0.54,0.46,0.54,0.46,0.50], 2025216)[1:], 1),
        ('Stat. P=5 d=0.05 (L=2.03M)', 30, lambda s: f"def8_stat_p5_2p05_s{s:02d}", *finite_periodic_bounds([0.55,0.45,0.55,0.45,0.50], 2025216)[1:], 1),
        ('Stat. P=5 d=0.06 (L=2.03M)', 30, lambda s: f"def8_stat_p5_2p06_s{s:02d}", *finite_periodic_bounds([0.56,0.44,0.56,0.44,0.50], 2025216)[1:], 1),
        ('Stat. P=5 d=0.10 (L=2.03M)', 30, lambda s: f"def7_stat_p5_2p10_s{s:02d}", *finite_periodic_bounds([0.60,0.40,0.60,0.40,0.50], 2025216)[1:], 1),
        ('Stat. P=5 d=0.15 (dMu<0)',   30, lambda s: f"def7_stat_p5_2p15_s{s:02d}", *finite_periodic_bounds([0.65,0.35,0.65,0.35,0.50], 2025216)[1:], 1),
        ('Stat. P=5 1-pair (0.65,0.35,0.5^3)', 30, lambda s: f"def7_stat_p5_1p15_s{s:02d}", *finite_periodic_bounds([0.65,0.35,0.50,0.50,0.50], 2025216)[1:], 1),
        ('Stat. P=7 (0.68,0.32,0.5^5)', 30, lambda s: f"def7_stat_p7_1p18_s{s:02d}", *finite_periodic_bounds([0.68,0.32,0.50,0.50,0.50,0.50,0.50], 2025216)[1:], 1),
        ('Stat. P=7 (0.60,0.40)^3,0.5', 30, lambda s: f"def7_stat_p7_3p10_s{s:02d}", *finite_periodic_bounds([0.60,0.40,0.60,0.40,0.60,0.40,0.50], 2025216)[1:], 1),
        ('Stat. P=7 (0.65,0.35)^3,0.5 (dMu<0)', 30, lambda s: f"def7_stat_p7_3p15_s{s:02d}", *finite_periodic_bounds([0.65,0.35,0.65,0.35,0.65,0.35,0.50], 2025216)[1:], 1),
        ('Stat. P=7 (0.60^3,0.40^3,0.5)', 30, lambda s: f"def7_stat_p7_3c10_s{s:02d}", *finite_periodic_bounds([0.60,0.60,0.60,0.40,0.40,0.40,0.50], 2025216)[1:], 1),
        ('Stat. P=8 coset-bal (gcd=2)',  30, lambda s: f"def8_stat_p8_2c10_s{s:02d}", *finite_periodic_bounds([0.60,0.60,0.40,0.40,0.50,0.50,0.50,0.50], 2025216)[1:], 1),
        ('Stat. P=11 (0.56,0.44)^5,0.5', 30, lambda s: f"r2_stat_p11_5p06_s{s:02d}", *finite_periodic_bounds(pv11_06, 2025216)[1:], 1),
        ('Stat. P=11 (0.60,0.40)^5,0.5', 30, lambda s: f"r2_stat_p11_5p10_s{s:02d}", *finite_periodic_bounds(pv11_10, 2025216)[1:], 1),
        ('Stat. P=11 (0.65,0.35)^5,0.5', 30, lambda s: f"r2_stat_p11_5p15_s{s:02d}", *finite_periodic_bounds(pv11_15, 2025216)[1:], 1),
        ('Stat. P=13 (0.56,0.44)^6,0.5', 30, lambda s: f"r2_stat_p13_6p06_s{s:02d}", *finite_periodic_bounds(pv13_06, 2025216)[1:], 1),
        ('Stat. P=13 (0.60,0.40)^6,0.5', 30, lambda s: f"r2_stat_p13_6p10_s{s:02d}", *finite_periodic_bounds(pv13_10, 2025216)[1:], 1),
        ('Stat. P=13 (0.65,0.35)^6,0.5', 30, lambda s: f"r2_stat_p13_6p15_s{s:02d}", *finite_periodic_bounds(pv13_15, 2025216)[1:], 1),
        ('Stat. P=17 (0.65,0.35)^8,0.5 (horizon)', 30, lambda s: f"r2_stat_p17_8p15_s{s:02d}", *finite_periodic_bounds(pv17_15, 2025216)[1:], 1),
        ('Stat. P=5 d=0.04 (4L=8.10M)',  30, lambda s: f"def8_L8M_stat_p5_2p04_s{s:02d}", *finite_periodic_bounds([0.54,0.46,0.54,0.46,0.50], 8100864)[1:], 1),
        ('Stat. P=5 d=0.05 (4L=8.10M)',  30, lambda s: f"def8_L8M_stat_p5_2p05_s{s:02d}", *finite_periodic_bounds([0.55,0.45,0.55,0.45,0.50], 8100864)[1:], 1),
        ('Packed w=3 on P=5 (w!=P)',     10, lambda s: f"def6_pack_w3_p5_2p10_s{s:02d}", *finite_periodic_bounds([0.60,0.40,0.60,0.40,0.50], 2025216)[1:], 3),
        ('Packed w=5 on P=5 (w=P ctrl)', 10, lambda s: f"def7_pack_w5_p5_2p10_s{s:02d}", *finite_periodic_bounds([0.60,0.40,0.60,0.40,0.50], 2025215)[1:], 5),
    ]
    t4_rows = []
    for lbl, n_s, tfn, L_low, U_up, w_div in t4_specs:
        his, kims, woo2s, woo6s, pbs, pbcs, h11s, h11cs = [], [], [], [], [], [], [], []
        for s in range(n_s):
            tag = tfn(s)
            jd = find_nist_json(tag)
            er = ev[tag]
            his.append(jd['h_assessed'] / w_div)
            kims.append(er['h_kim_bs'])
            woo2s.append(woo_dual_val(jd, er, 2) / w_div)
            woo6s.append(woo_dual_val(jd, er, 6) / w_div)
            pbs.append((min(er['pb_sym'], w_div * er['pb_bit']) if w_div > 1 else er['pb_bit']) / w_div)
            pbcs.append((min(er['pbc_sym'], w_div * er['pbc_bit']) if w_div > 1 else er['pbc_bit']) / w_div)
            h11s.append(h11_val(jd, er, 'ql') / w_div)
            h11cs.append(h11_val(jd, er, 'ch') / w_div)
        rec = {
            'label': lbl, 'n': n_s, 'L_low': round(L_low, 4), 'U_up': round(U_up, 4),
            'hi_mean': round(float(np.mean(his)), 4), 'hi_sd': round(float(np.std(his, ddof=1)), 4),
            'hi_over_U': int(np.sum(np.array(his) > U_up)),
            'kim_mean': round(float(np.mean(kims)), 4), 'kim_over_U': int(np.sum(np.array(kims) > U_up)),
            'woo2_mean': round(float(np.mean(woo2s)), 4), 'woo2_over_U': int(np.sum(np.array(woo2s) > U_up)),
            'woo6_mean': round(float(np.mean(woo6s)), 4), 'woo6_over_U': int(np.sum(np.array(woo6s) > U_up)),
            'pb_mean': round(float(np.mean(pbs)), 4), 'pb_over_L': int(np.sum(np.array(pbs) > L_low)),
            'pbc_mean': round(float(np.mean(pbcs)), 4), 'pbc_over_L': int(np.sum(np.array(pbcs) > L_low)),
            'h11_mean': round(float(np.mean(h11s)), 4), 'h11_sd': round(float(np.std(h11s, ddof=1)), 4),
            'h11_over_L': int(np.sum(np.array(h11s) > L_low)),
            'h11c_mean': round(float(np.mean(h11cs)), 4), 'h11c_over_L': int(np.sum(np.array(h11cs) > L_low)),
            'h11_over_U': int(np.sum(np.array(h11s) > U_up)),
            'h11c_over_U': int(np.sum(np.array(h11cs) > U_up)),
        }
        t4_rows.append(rec)
        log(f"  {lbl:38s} [L={rec['L_low']:.4f}]: HI={rec['hi_mean']:.4f}({rec['hi_over_U']:2d}/{n_s}) | "
            f"Kim={rec['kim_mean']:.4f}({rec['kim_over_U']:2d}/{n_s}) | Woo6={rec['woo6_mean']:.4f}({rec['woo6_over_U']:2d}/{n_s}) | "
            f"HI11(QL)={rec['h11_mean']:.4f}({rec['h11_over_L']}/{n_s}) | HI11(Ch)={rec['h11c_mean']:.4f}({rec['h11c_over_L']}/{n_s})")
    summary['table4_defects_periodic'] = t4_rows

    # Per-estimator 10-estimator breakdown for Appendix A (Table A.1)
    per10_specs = [
        ('P=5, 2-pair d=0.06', [0.56,0.44,0.56,0.44,0.50], lambda s: f'def8_stat_p5_2p06_s{s:02d}'),
        ('P=5, 2-pair d=0.10', [0.60,0.40,0.60,0.40,0.50], lambda s: f'def7_stat_p5_2p10_s{s:02d}'),
        ('P=5, 2-pair d=0.15', [0.65,0.35,0.65,0.35,0.50], lambda s: f'def7_stat_p5_2p15_s{s:02d}'),
        ('P=7, 3-pair d=0.10', [0.60,0.40,0.60,0.40,0.60,0.40,0.50], lambda s: f'def7_stat_p7_3p10_s{s:02d}'),
        ('P=8, coset d=0.10',  [0.60,0.60,0.40,0.40,0.50,0.50,0.50,0.50], lambda s: f'def8_stat_p8_2c10_s{s:02d}'),
        ('P=11, 5-pair d=0.15', pv11_15, lambda s: f'r2_stat_p11_5p15_s{s:02d}'),
        ('P=13, 6-pair d=0.10', pv13_10, lambda s: f'r2_stat_p13_6p10_s{s:02d}'),
        ('P=13, 6-pair d=0.15', pv13_15, lambda s: f'r2_stat_p13_6p15_s{s:02d}'),
        ('P=17, 8-pair d=0.15', pv17_15, lambda s: f'r2_stat_p17_8p15_s{s:02d}'),
    ]
    per10_rows = []
    for lbl, pv, tfn in per10_specs:
        _, ll, uu = finite_periodic_bounds(pv, 2025216)
        row10: dict[str, Any] = {'label': lbl, 'U_up': round(uu, 4), 'estimators': {}}
        per_e: dict[str, list[float]] = {e: [] for e in ALL_SHORTS}
        for s in range(30):
            jd = find_nist_json(tfn(s))
            for e in ALL_SHORTS:
                per_e[e].append(jd['orig'][e])
        for e in ALL_SHORTS:
            row10['estimators'][e] = {
                'mean': round(float(np.mean(per_e[e])), 4),
                'over_U': int(sum(v > uu for v in per_e[e])),
            }
        per10_rows.append(row10)
    summary['appendix_per10_periodic'] = per10_rows

    # Figure 3 continuous sweep
    fig3_sweep = []
    for d_int in (3, 4, 5, 6, 7, 8, 10, 15, 30):
        dv = d_int / 100.0
        pfx = f"def7_stat_p5_2p{d_int:02d}" if d_int in (10, 15) else f"def8_stat_p5_2p{d_int:02d}"
        hr, ll, uu = finite_periodic_bounds([0.5+dv, 0.5-dv, 0.5+dv, 0.5-dv, 0.5], 2025216)
        his, kims, woo6s, h11s, h11cs = [], [], [], [], []
        for s in range(30):
            tag = f"{pfx}_s{s:02d}"
            jd = find_nist_json(tag)
            er = ev[tag]
            his.append(jd['h_assessed'])
            kims.append(er['h_kim_bs'])
            woo6s.append(er['woo_bit_a6'])
            h11s.append(h11_val(jd, er, 'ql'))
            h11cs.append(h11_val(jd, er, 'ch'))
        fig3_sweep.append({
            'delta': dv, 'h_rate': round(hr, 4), 'L_low': round(ll, 4), 'U_up': round(uu, 4),
            'hi_mean': round(float(np.mean(his)), 4), 'hi_sd': round(float(np.std(his, ddof=1)), 4),
            'kim_mean': round(float(np.mean(kims)), 4), 'woo6_mean': round(float(np.mean(woo6s)), 4),
            'h11_mean': round(float(np.mean(h11s)), 4), 'h11_sd': round(float(np.std(h11s, ddof=1)), 4),
            'h11c_mean': round(float(np.mean(h11cs)), 4),
            'hi_over_U': int(np.sum(np.array(his) > uu)),
            'kim_over_U': int(np.sum(np.array(kims) > uu)),
            'woo6_over_U': int(np.sum(np.array(woo6s) > uu)),
            'h11_over_L': int(np.sum(np.array(h11s) > ll)),
        })
    summary['fig3_p5_sweep'] = fig3_sweep
    summary['p5_4L'] = [
        {'delta': 0.04, 'hi_over_U': next(r['hi_over_U'] for r in t4_rows if 'd=0.04 (4L' in r['label'])},
        {'delta': 0.05, 'hi_over_U': next(r['hi_over_U'] for r in t4_rows if 'd=0.05 (4L' in r['label'])},
    ]

    L_12 = [500000, 700000, 900000, 1000000, 1200000, 1500000,
            1800000, 2025216, 2500000, 3000000, 3600000, 4000000]
    fig2_lsweep = []
    for Lv in L_12:
        tts, pbs, pbcs, woos = [], [], [], []
        for s in range(20):
            tag = f"lsweep_L{Lv}_s{s}"
            jd = find_nist_json(tag)
            er = ev[tag]
            tts.append(jd['orig']['t-Tuple'])
            pbs.append(er['pb_bit'])
            pbcs.append(er['pbc_bit'])
            woos.append(er['woo_bit_a6'])
        fig2_lsweep.append({
            'L': Lv,
            'tt_mean': round(float(np.mean(tts)), 4), 'tt_sd': round(float(np.std(tts, ddof=1)), 4),
            'pb_mean': round(float(np.mean(pbs)), 4), 'pb_sd': round(float(np.std(pbs, ddof=1)), 4),
            'pbc_mean': round(float(np.mean(pbcs)), 4), 'pbc_sd': round(float(np.std(pbcs, ddof=1)), 4),
            'woo6_mean': round(float(np.mean(woos)), 4),
        })
    summary['fig2_lsweep'] = fig2_lsweep

    # =========================================================================
    # TABLE 5: Real Hardware TRNG Datasets + NIST Physical + Compact Decimal
    # =========================================================================
    fpga_windows: dict[str, list[dict[str, Any]]] = {'gold': [], 'atk': []}
    for mode, pfx in [('gold', 'fpga_gold_w'), ('atk', 'fpga_atk_w')]:
        for widx in range(5):
            tag = f"{pfx}{widx}"
            jd = find_nist_json(tag)
            er = ev[tag]
            min_est = min(jd['orig'].items(), key=lambda kv: kv[1])
            fpga_windows[mode].append({
                'tag': tag, 'L': er['L'], 'w': 1,
                'h_assessed': round(jd['h_assessed'], 4),
                'binding_est': min_est[0],
                'orig_10': {k: round(v, 4) for k, v in jd['orig'].items()},
                'kim': round(er['h_kim_bs'], 4),
                'woo6': round(er['woo_bit_a6'], 4),
                'pb_ql': round(er['pb_bit'], 4),
                'pb_ch': round(er['pbc_bit'], 4),
                'h11_ql': round(h11_val(jd, er, 'ql'), 4),
                'h11_ch': round(h11_val(jd, er, 'ch'), 4),
            })

    hw_singles = []
    for tag, desc in [
        ('fpga_k10_nat',   'Spartan-6 FPGA post-hoc mod-10 LUT: Natural BCD (w=4, k=10)'),
        ('fpga_k10_xs3',   'Spartan-6 FPGA post-hoc mod-10 LUT: Excess-3 (w=4, k=10)'),
        ('fpga_k10_opt',   'Spartan-6 FPGA post-hoc mod-10 LUT: C* optimal (w=4, k=10)'),
        ('nist_ringosc',   'NIST physical ring oscillator (w=1, L=10^6)'),
        ('nist_truerand1', 'NIST physical truerand 1-bit (w=1, L=10^6)'),
        ('nist_truerand4', 'NIST physical truerand 4-bit (w=4, k=16, L=10^6)'),
        ('nist_truerand8', 'NIST physical truerand 8-bit (w=8, k=256, L=10^6)'),
        ('nist_normal8',   'NIST quantized Gaussian noise (w=8, L=10^6)'),
        ('xsmb_true_nat',  'Mechanical 10-ball decimal draws: Natural BCD (w=4, L=843,588)'),
        ('xsmb_true_xs3',  'Mechanical 10-ball decimal draws: Excess-3 (w=4, L=843,588)'),
        ('xsmb_true_opt',  'Mechanical 10-ball decimal draws: C* optimal (w=4, L=843,588)'),
    ]:
        jd = find_nist_json(tag)
        er = ev[tag]
        wv = jd['word_size']
        row = {
            'tag': tag, 'desc': desc, 'L': er['L'], 'w': wv, 'k_obs': er['k_obs'],
            'h_assessed': round(jd['h_assessed'], 4),
            'h_orig': round(jd['h_orig'], 4) if jd['h_orig'] is not None else None,
            'wh_bs': round(wv * jd['h_bs'], 4) if jd['h_bs'] is not None else None,
            'w_kim': round(wv * er['h_kim_bs'], 4),
            'woo6_dual': round(woo_dual_val(jd, er, 6), 4),
            'camc_sym': round(er['h_camc_sym'], 4),
            'h11_ql': round(h11_val(jd, er, 'ql'), 4),
            'h11_ch': round(h11_val(jd, er, 'ch'), 4),
        }
        hw_singles.append(row)
        log(f"  {tag:16s} (w={wv}): HI={row['h_assessed']:.4f} (Ho={row['h_orig']}, wHb={row['wh_bs']}) | Kim={row['w_kim']:.4f} | Woo6={row['woo6_dual']:.4f} | HI11={row['h11_ql']:.4f}/{row['h11_ch']:.4f}")

    summary['table5_fpga_windows'] = fpga_windows
    summary['table5_hw_and_decimal'] = hw_singles

    (V11 / 'v11_metrics_summary.json').write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding='utf-8')
    (V11 / 'v11_tables_report.md').write_text('\n'.join(lines) + '\n', encoding='utf-8')
    print(f"\nSaved complete V11.1 summary to {V11 / 'v11_metrics_summary.json'}")


if __name__ == '__main__':
    main()
