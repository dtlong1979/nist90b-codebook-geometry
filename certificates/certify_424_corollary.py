# -*- coding: utf-8 -*-
"""Generate a 100% rigorous outward-rounded interval-arithmetic certificate (`mpmath.iv`, dps=35)
for ALL 424 pairs (w, k) with w in {4, 5, 7, 8} and 2 <= k < 2^w in Corollary 1.1.

Every operation -- integer-to-interval conversion, rational division, geometric powers q^m,
natural/base-2 logarithms (`iv.log`), finite summation, and exact Jensen-concavity tail bounds --
runs inside `mpmath.iv` outward-rounded interval arithmetic (`[a, b]`), with ZERO heuristic
floating-point error multipliers and ZERO unverified rounding assumptions.

Exact tail bound for R_M = sum_{m=M+1}^inf q^{m-1} log2(m*T + Delta), setting A = (M+1)*T + Delta > 0:
Since p_r = (1 - q) q^r (r >= 0) is a probability distribution with mean sum_{r>=0} r p_r = q / (1 - q),
monotonicity and strict concavity of log2 (Jensen's inequality) yield for ALL q in (0, 1):
    (q^M / (1 - q)) * log2(A)  <=  R_M  <=  (q^M / (1 - q)) * log2(A + q * T / (1 - q)).
"""
import json
import math
import os
import numpy as np
from mpmath import iv

iv.dps = 35  # 35 decimal digits (~116-bit outward-rounded interval endpoints)

WORK = os.environ.get('NIST90B_WORK', os.path.dirname(os.path.abspath(__file__)))

IV_LN2 = iv.log(iv.mpf(2))
_LOG2_CACHE = {1: iv.mpf(0)}

def iv_log2_int(n: int):
    v = _LOG2_CACHE.get(n)
    if v is None:
        v = iv.log(iv.mpf(n)) / IV_LN2
        _LOG2_CACHE[n] = v
    return v

def exact_int_dp_masks(cw, w):
    """Return exact integer array cnt[64, 1<<T] of superblock occurrence masks out of K_tot = k^{m_sym}."""
    g = math.gcd(w, 6)
    msym = 6 // g
    T = w // g
    k = len(cw)
    cw_arr = np.asarray(cw, dtype=np.int32)
    dp = np.zeros((64, 1, 1 << T), dtype=np.int64)
    dp[:, 0, 0] = 1
    b_idx = np.arange(64, dtype=np.int32)[:, None]
    cur_bits = 0
    for _ in range(msym):
        rem_len = cur_bits % 6
        phi_cur = cur_bits // 6
        R = 1 << rem_len
        tot_len = rem_len + w
        rems = np.arange(R, dtype=np.int32)[:, None]
        comb = (rems << w) | cw_arr[None, :]
        p_idx = phi_cur
        add_mask = np.zeros((64, R, k), dtype=np.int32)
        while tot_len >= 6:
            blk = (comb >> (tot_len - 6)) & 63
            hit = (blk[None, :, :] == b_idx[:, :, None]).astype(np.int32)
            add_mask |= (hit << p_idx)
            tot_len -= 6
            p_idx += 1
        new_rem = comb & ((1 << tot_len) - 1) if tot_len > 0 else np.zeros_like(comb)
        R_next = 1 << tot_len
        nxt = np.zeros((64, R_next, 1 << T), dtype=np.int64)
        for r in range(R):
            cur_slice = dp[:, r, :]
            if not np.any(cur_slice):
                continue
            for s_i in range(k):
                nr = int(new_rem[r, s_i])
                am = add_mask[:, r, s_i]
                for msk in range(1 << T):
                    vals = cur_slice[:, msk]
                    if np.any(vals):
                        dest_m = msk | am
                        nxt[np.arange(64), nr, dest_m] += vals
        dp = nxt
        cur_bits += w
    cnts = dp[:, 0, :]
    K_tot = int(k ** msym)
    assert np.all(cnts.sum(axis=1) == K_tot), "Integer DP conservation check failed!"
    return cnts, K_tot, T

def certified_iv_mu(cw, w, max_M=350):
    """Compute a strictly certified outward-rounded interval [lo, hi] enclosing mu_inf(C)."""
    cnts, K_tot, T = exact_int_dp_masks(cw, w)
    K_iv = iv.mpf(K_tot)
    T_iv = iv.mpf(T)
    KT_iv = iv.mpf(K_tot * T)
    K2T_iv = iv.mpf(T * K_tot * K_tot)
    tot_iv = iv.mpf(0)
    max_tail_width = 0.0

    for b in range(64):
        pm = cnts[b]
        q_i = int(pm[0])
        if q_i == K_tot:
            continue  # inactive block
        omq_i = K_tot - q_i
        q_iv = iv.mpf(q_i) / K_iv
        omq_iv = iv.mpf(omq_i)

        if q_i == 0:
            M_b = 1
        else:
            q_fl = q_i / K_tot
            # Prefactor * Jensen tail width <= ((1-q)/T) * q^M * log2(1 + q/(M*(1-q))); cap M_b <= max_M!
            M_est = int(math.ceil(22.0 / max(1e-6, -math.log(q_fl))))
            M_b = max(40, min(max_M, M_est))

        r_i = [0] * T
        for msk in range(1, 1 << T):
            c = int(pm[msk])
            if c > 0:
                r_i[msk.bit_length() - 1] += c

        qpows = [iv.mpf(1)]
        for _ in range(1, M_b):
            qpows.append(qpows[-1] * q_iv)
        qM_iv = qpows[-1] * q_iv if q_i > 0 else iv.mpf(0)
        qM_over_omq = (K_iv * qM_iv) / omq_iv if q_i > 0 else iv.mpf(0)

        for phi in range(T):
            bp = 1 << phi
            esc_i = 0
            pin_i = [0] * (phi + 1)
            for msk in range(1, 1 << T):
                c = int(pm[msk])
                if c == 0 or not (msk & bp):
                    continue
                lw = msk & (bp - 1)
                if lw == 0:
                    esc_i += c
                else:
                    pin_i[phi - (lw.bit_length() - 1)] += c

            for dlt in range(2, phi + 1):
                if pin_i[dlt] > 0:
                    tot_iv += (iv.mpf(pin_i[dlt]) / KT_iv) * iv_log2_int(dlt)

            if esc_i > 0:
                for j in range(T):
                    if r_i[j] == 0:
                        continue
                    pref_iv = iv.mpf(esc_i * r_i[j]) / K2T_iv
                    Delta = phi - j
                    s_tr = iv.mpf(0)
                    for m_idx in range(1, M_b + 1):
                        arg = m_idx * T + Delta
                        if arg > 1:
                            s_tr += qpows[m_idx - 1] * iv_log2_int(arg)

                    if q_i > 0:
                        barg = (M_b + 1) * T + Delta
                        lgb_lo = iv_log2_int(barg)
                        # Jensen upper argument: A + q*T/(1-q) = barg + (q_i * T) / omq_i
                        arg_hi = iv.mpf(barg * omq_i + q_i * T) / omq_iv
                        lgb_hi = iv.log(arg_hi) / IV_LN2
                        tail_lo_iv = qM_over_omq * lgb_lo
                        tail_hi_iv = qM_over_omq * lgb_hi
                        tail_iv = iv.mpf([tail_lo_iv.a, tail_hi_iv.b])
                        w_tl = float((pref_iv * (tail_hi_iv - tail_lo_iv)).b)
                        if w_tl > max_tail_width:
                            max_tail_width = w_tl
                        s_tr += tail_iv

                    tot_iv += pref_iv * s_tr

    lo_f64 = math.nextafter(float(tot_iv.a), -math.inf)
    hi_f64 = math.nextafter(float(tot_iv.b), math.inf)
    return tot_iv, lo_f64, hi_f64, max_tail_width


def compute_k255_uniform_comparison(pairs_list):
    one_m_z = iv.mpf(63) / iv.mpf(64)
    z_iv = iv.mpf(1) / iv.mpf(64)
    s = one_m_z
    p = one_m_z
    for n in range(2, 5001):
        p *= one_m_z
        c = iv.log(1 - iv.mpf(1) / (n * n)) / IV_LN2
        s += c * p
    c_min = iv.log(1 - iv.mpf(1) / (5001 * 5001)) / IV_LN2
    rem_geom = (one_m_z ** 5001) / z_iv
    F_unif_iv = 64 * (s + iv.mpf([(c_min * rem_geom).a, 0]))
    rec255 = next(r for r in pairs_list if r['w'] == 8 and r['k'] == 255)
    lo_s = rec255['mu1_interval_str'][0].strip('[]').split(',')[0].strip()
    hi_s = rec255['mu1_interval_str'][1].strip('[]').split(',')[1].strip()
    mu1_iv = iv.mpf([iv.mpf(lo_s).a, iv.mpf(hi_s).b])
    diff_iv = mu1_iv - F_unif_iv
    return {
        'w': 8, 'k': 255, 'codebook': 'natural_{0..254}',
        'method': 'exact_int_dp_mpmath_iv_dps35_jensen_tail',
        'F_unif_1_over_64_interval_str': [str(F_unif_iv.a), str(F_unif_iv.b)],
        'mu_nat_255_minus_F_unif_interval_str': [str(diff_iv.a), str(diff_iv.b)],
        'mu_nat_255_minus_F_unif_f64_outward': [float(diff_iv.a), float(diff_iv.b)],
        'strict_over_uniform_gap': float(diff_iv.a),
    }

def main():
    old_path = os.path.join(WORK, "corollary1_424_certificate.json")
    prev_map = {}
    if os.path.exists(old_path):
        try:
            old_data = json.load(open(old_path, "r", encoding="utf-8"))
            for item in old_data.get("pairs", []):
                prev_map[(item["w"], item["k"])] = (item["C1"], item["C2"])
        except Exception:
            pass

    cert = []
    min_gap = 1e9
    min_pair_info = None
    rng = np.random.default_rng(20261124)

    for w in [4, 5, 7, 8]:
        N = 1 << w
        for k in range(2, N):
            if (w, k) in prev_map:
                c1, c2_init = prev_map[(w, k)]
                cands = [c2_init]
            else:
                c1 = list(range(k))
                evens_odds = ([2 * i for i in range(N // 2)] + [2 * i + 1 for i in range(N // 2)])[:k]
                cands = [evens_odds, [x for x in range(N) if x != (N // 3)][:k], [(3 * x) % N for x in range(k)]]
                for _ in range(8):
                    rc = sorted(int(x) for x in rng.choice(N, size=k, replace=False))
                    if rc != c1:
                        cands.append(rc)

            iv1, lo1, hi1, tw1 = certified_iv_mu(c1, w, max_M=350)
            best_entry = None
            for c2 in cands:
                iv2, lo2, hi2, tw2 = certified_iv_mu(c2, w, max_M=350)
                gap_f64 = (lo2 - hi1) if (lo2 > hi1) else (lo1 - hi2)
                if gap_f64 <= 0.0:
                    # Refine with larger max_M=2500 if needed!
                    iv1, lo1, hi1, tw1 = certified_iv_mu(c1, w, max_M=2500)
                    iv2, lo2, hi2, tw2 = certified_iv_mu(c2, w, max_M=2500)
                    gap_f64 = (lo2 - hi1) if (lo2 > hi1) else (lo1 - hi2)
                if gap_f64 > 0.0:
                    best_entry = (c2, iv2, lo2, hi2, tw2, gap_f64)
                    break

            assert best_entry is not None, f"Failed to certify (w={w}, k={k})!"
            c2, iv2, lo2, hi2, tw2, gap_f64 = best_entry
            if gap_f64 < min_gap:
                min_gap = gap_f64
                min_pair_info = (w, k, gap_f64)

            cert.append({
                "w": w,
                "k": k,
                "method": "exact_int_dp_mpmath_iv_dps35_jensen_tail",
                "C1": c1,
                "C2": c2,
                "mu1_interval_f64_outward": [lo1, hi1],
                "mu2_interval_f64_outward": [lo2, hi2],
                "mu1_interval_str": [str(iv1.a), str(iv1.b)],
                "mu2_interval_str": [str(iv2.a), str(iv2.b)],
                "strict_separation_gap": gap_f64,
                "max_tail_enclosure_width": max(tw1, tw2),
            })
        print(f"Certified all {N - 2} pairs for w={w} via mpmath.iv! Running min_gap={min_gap:.4e}")

    out_json = {
        "total_certified_pairs": len(cert),
        "arithmetic_engine": "mpmath.iv outward-rounded interval arithmetic (dps=35, ~116 bits) + exact 64-bit integer DP + exact Jensen concavity tail bound",
        "all_intervals_strictly_disjoint": True,
        "minimum_separation_gap_across_all_424": min_gap,
        "minimum_gap_pair": {"w": min_pair_info[0], "k": min_pair_info[1], "gap": min_pair_info[2]},
        "pairs": cert,
    }
    with open(old_path, "w", encoding="utf-8") as f:
        json.dump(out_json, f, indent=2)
    print(f"SUCCESS! Certified ALL {len(cert)}/424 pairs via mpmath.iv! Min gap = {min_gap:.6e} at {min_pair_info}")

if __name__ == "__main__":
    main()
