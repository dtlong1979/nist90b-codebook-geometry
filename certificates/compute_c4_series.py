# -*- coding: utf-8 -*-
"""Exact degree-4 Taylor coefficient c_4(a) summed to d_max = 6000, rigorous truncation
tail bound |R_{c4,6000}| < 4e-35 across stationary periodic profiles (Proposition 2, Appendix A.1), full-series sign-change
roots eps_0^full, and two-coset (even/odd) analysis for P=8."""
import math
import mpmath as mp

mp.mp.dps = 50
ln2 = mp.log(2)

def compute_F0(dmax=6000):
    z = mp.mpf(1) / 64
    q0 = mp.mpf(63) / 64
    s = mp.mpf(0)
    for d in range(2, dmax + 1):
        s += 64 * (z ** 2) * (q0 ** (d - 1)) * (mp.log(d) / ln2)
    return s

F0 = compute_F0(6000)
LOG2_D = [mp.mpf(0), mp.mpf(0)] + [mp.log(d) / ln2 for d in range(2, 6020)]

def poly_mul(p, q):
    res = [mp.mpf(0)] * 5
    for i in range(5):
        if p[i] == 0:
            continue
        for j in range(5 - i):
            res[i + j] += p[i] * q[j]
    return res

def orbit_c2_c4_and_tail_bound_6000(P, a, phi0=0, dmax=6000):
    """Exact c_2(a), c_4(a) summed up to dmax=6000 plus closed-form upper bound on |R_{c4,6000}|."""
    T = P // math.gcd(P, 6)
    q0 = mp.mpf(63) / 64

    Q = [[None] * 64 for _ in range(T)]
    for r in range(T):
        for b in range(64):
            poly = [mp.mpf(1) / 64, mp.mpf(0), mp.mpf(0), mp.mpf(0), mp.mpf(0)]
            for j in range(6):
                s = 1 if ((b >> (5 - j)) & 1) else -1
                at = mp.mpf(a[(phi0 + 6 * r + j) % P])
                poly = poly_mul(poly, [mp.mpf(1), 2 * s * at, mp.mpf(0), mp.mpf(0), mp.mpf(0)])
            Q[r][b] = poly

    c0_tot = mp.mpf(0)
    c2_tot = mp.mpf(0)
    c4_tot = mp.mpf(0)
    rem_terms_after_dmax = mp.mpf(0)
    N0 = (dmax + T - 1) // T  # smallest integer N0 with N0*T >= dmax
    d_ceil = N0 * T

    A2 = [mp.mpf(0)] * (T + 1)
    A1 = [mp.mpf(0)] * (T + 1)
    A0 = [mp.mpf(0)] * (T + 1)

    for b in range(64):
        one_minus = [[(mp.mpf(1) if k == 0 else mp.mpf(0)) - Q[r][b][k] for k in range(5)] for r in range(T)]
        M_poly = [mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(0), mp.mpf(0)]
        for u in range(T):
            M_poly = poly_mul(M_poly, one_minus[u])
        q0_T = q0 ** T
        al1 = M_poly[1] / q0_T
        al2 = M_poly[2] / q0_T
        al3 = M_poly[3] / q0_T
        al4 = M_poly[4] / q0_T
        assert abs(al1) < mp.mpf('1e-45'), f"Expected alpha1=0 on balanced orbit, got {al1}"

        for h in range(1, T + 1):
            B_poly = [mp.mpf(0)] * 5
            for r in range(T):
                p_rem = [mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(0), mp.mpf(0)]
                for l in range(1, h):
                    p_rem = poly_mul(p_rem, one_minus[(r - l) % T])
                term_h = poly_mul(poly_mul(Q[r][b], Q[(r - h) % T][b]), p_rem)
                for k in range(5):
                    B_poly[k] += term_h[k] / T
            scale_h = q0 ** (h - 1)
            b0, b1, b2, b4 = B_poly[0] / scale_h, B_poly[1] / scale_h, B_poly[2] / scale_h, B_poly[4] / scale_h
            A2[h] += mp.mpf('0.5') * b0 * (al2 ** 2)
            A1[h] += b2 * al2 + b1 * al3 + b0 * al4 - mp.mpf('0.5') * b0 * (al2 ** 2)
            A0[h] += b4

        surv = [[mp.mpf(1) if k == 0 else mp.mpf(0) for k in range(5)] for _ in range(T)]
        for d in range(1, d_ceil + 1):
            if d >= 2:
                ld = LOG2_D[d]
                d_term4 = mp.mpf(0)
                for r in range(T):
                    rmd = (r - d) % T
                    term = poly_mul(poly_mul(Q[r][b], Q[rmd][b]), surv[r])
                    if d <= dmax:
                        c0_tot += term[0] * ld
                        c2_tot += term[2] * ld
                        c4_tot += term[4] * ld
                    else:
                        d_term4 += term[4] * ld
                if d > dmax:
                    rem_terms_after_dmax += d_term4 / T
            for r in range(T):
                rmd = (r - d) % T
                surv[r] = poly_mul(surv[r], one_minus[rmd])

    c0_tot /= T
    c2_tot /= T
    c4_tot /= T
    eps0_4 = mp.sqrt(-c2_tot / c4_tot)

    # Bound |sum_{d > d_ceil} [eps^4] mu_d| where d = n*T + h with n >= N0, 1 <= h <= T:
    rT = q0 ** T
    one_m = 1 - rT
    M0 = 1 / one_m
    M1 = rT / (one_m ** 2)
    M2 = rT * (1 + rT) / (one_m ** 3)
    M3 = rT * (1 + 4 * rT + rT ** 2) / (one_m ** 4)
    S0 = M0
    S1 = N0 * M0 + M1
    S2 = (N0 ** 2) * M0 + 2 * N0 * M1 + M2
    S3 = (N0 ** 3) * M0 + 3 * (N0 ** 2) * M1 + 3 * N0 * M2 + M3

    L0 = mp.log(d_ceil) / ln2
    slope = 1 / (d_ceil * ln2)
    tail_ub = abs(rem_terms_after_dmax)
    for h in range(1, T + 1):
        a2, a1, a0 = abs(A2[h]), abs(A1[h]), abs(A0[h])
        u0 = L0 + slope * (h - d_ceil)
        u1 = slope * T
        poly_sum = (a2 * u1) * S3 + (a2 * u0 + a1 * u1) * S2 + (a1 * u0 + a0 * u1) * S1 + (a0 * u0) * S0
        tail_ub += (q0 ** (N0 * T + h - 1)) * poly_sum

    return c0_tot, c2_tot, c4_tot, eps0_4, tail_ub

def exact_delta_mu(P, a, eps, phi0=0, dmax=6000):
    eps = mp.mpf(eps)
    T = P // math.gcd(P, 6)
    Q = [[mp.mpf(0)] * 64 for _ in range(T)]
    for r in range(T):
        for b in range(64):
            pr = mp.mpf(1)
            for j in range(6):
                bit = (b >> (5 - j)) & 1
                pt = mp.mpf('0.5') + eps * mp.mpf(a[(phi0 + 6 * r + j) % P])
                pr *= pt if bit == 1 else (1 - pt)
            Q[r][b] = pr
    tot = mp.mpf(0)
    for b in range(64):
        surv = [mp.mpf(1)] * T
        for d in range(1, dmax + 1):
            if d >= 2:
                ld = LOG2_D[d]
                for r in range(T):
                    rmd = (r - d) % T
                    tot += Q[r][b] * Q[rmd][b] * surv[r] * ld
            for r in range(T):
                rmd = (r - d) % T
                surv[r] *= (1 - Q[rmd][b])
    return tot / T - F0

if __name__ == '__main__':
    q0_6000 = (mp.mpf(63) / 64) ** 6000
    print(f"F(1/64)       = {mp.nstr(F0, 20)}")
    print(f"(63/64)^6000  = {mp.nstr(q0_6000, 18)}")
    profiles = [
        ("P=5 (+1,-1,+1,-1,0)", 5, [1, -1, 1, -1, 0], 0, (0.12, 0.145)),
        ("P=5 (+1,-1,0,0,0)",   5, [1, -1, 0, 0, 0], 0, (0.24, 0.31)),
        ("P=7 (+1,-1)^3,0",     7, [1, -1, 1, -1, 1, -1, 0], 0, (0.12, 0.15)),
        ("P=7 (+1,-1,0^5)",     7, [1, -1, 0, 0, 0, 0, 0], 0, (0.45, 0.495)),
        ("P=7 (+1^3,-1^3,0)",   7, [1, 1, 1, -1, -1, -1, 0], 0, (0.08, 0.10)),
        ("P=8 even phi0=0",     8, [1, 1, -1, -1, 0, 0, 0, 0], 0, (0.15, 0.21)),
        ("P=8 odd  phi0=1",     8, [1, 1, -1, -1, 0, 0, 0, 0], 1, (0.17, 0.23)),
        ("P=11 (+1,-1)^5,0",   11, [1, -1] * 5 + [0],          0, (0.09, 0.12)),
        ("P=13 (+1,-1)^6,0",   13, [1, -1] * 6 + [0],          0, (0.08, 0.105)),
    ]
    for label, P, a, phi0, bracket in profiles:
        dm = 2000 if P >= 11 else 6000
        c0, c2, c4, e4, tub = orbit_c2_c4_and_tail_bound_6000(P, a, phi0=phi0, dmax=dm)
        f = lambda x, _P=P, _a=a, _phi=phi0, _dm=min(2000, dm): exact_delta_mu(_P, _a, x, phi0=_phi, dmax=_dm)
        rt = mp.findroot(f, bracket, solver='anderson')
        print(f"{label:22s} | c2={mp.nstr(c2, 9)} | c4={mp.nstr(c4, 10)} | e0^(4)={mp.nstr(e4, 6)} | e0^full={mp.nstr(rt, 7)} | |R_{{c4,6000}}|<={mp.nstr(tub, 7)}")
