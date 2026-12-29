#!/usr/bin/env python3
"""
Rigorous 65-digit outward-rounded interval-arithmetic dual verifier (mpmath.iv).

Verifies all 137 certified lower bounds in data/certificate.json (both finite d and d = inf)
directly from the concave dual upper bound:
    S_n(K) <= lam + sup_{a >= 0} G(a),
    G(a)   = E[psi(a r^2)] - (n / (4 D)) * a,
    psi(z) = z / (8 lam)           if sqrt(z) <= 4 lam,
             sqrt(z) - 2 lam       if sqrt(z) > 4 lam,
where D = d and r^2 ~ Beta(n/2, (d-n)/2) for finite d, or D = 1 and r^2 ~ chi_n^2 for d = inf.

All incomplete Beta and lower incomplete Gamma integrals are enclosed using strictly positive-term
series (DLMF 8.17.8 for B_s(p, q) and the standard positive power series for gamma(a, u)) with
explicit geometric tail enclosures [0, tail_hi] in 65-digit mpmath.iv arithmetic (zero cancellation,
zero floating-point rounding gaps).

Concavity of G(a) implies that G'(a1).a >= 0 and G'(a2).b <= 0 strictly certifies
    sup_{a >= 0} G(a) <= G(a1) + G'(a1) * (a2 - a1),
yielding a rigorous interval enclosure of K_G(d -> n) >= (1 - lam) / (lam + sup G).
"""

import json
import sys
from fractions import Fraction as F
from pathlib import Path

import mpmath as mp


def frac_to_iv(q: F):
    """Exact outward-rounded mpmath.iv enclosure of a Python Fraction."""
    return mp.iv.mpf(q.numerator) / mp.iv.mpf(q.denominator)


def iv_inc_beta_lower(p_num: int, q_num: int, s_iv, half_p: bool = True, half_q: bool = True):
    """
    Rigorous outward-rounded interval enclosure of B_s(p, q) = int_0^s t^(p-1) (1-t)^(q-1) dt
    using the strictly positive-term hypergeometric representation (DLMF 8.17.8):
        B_s(p, q) = (s^p (1-s)^q / p) * sum_{k=0}^inf [(p+q)_k / (p+1)_k] * s^k.
    For s > 1/2, uses B_s(p, q) = B(p, q) - B_{1-s}(q, p) so the series argument is always <= 1/2.
    """
    iv = mp.iv
    p = iv.mpf(p_num) / 2 if half_p else iv.mpf(p_num)
    q = iv.mpf(q_num) / 2 if half_q else iv.mpf(q_num)

    if float(s_iv.b) > 0.5:
        total = iv.gamma(p) * iv.gamma(q) / iv.gamma(p + q)
        comp = iv_inc_beta_lower(q_num, p_num, iv.mpf(1) - s_iv, half_p=half_q, half_q=half_p)
        return total - comp

    pref = (s_iv ** p) * ((iv.mpf(1) - s_iv) ** q) / p
    term = iv.mpf(1)
    total_sum = term
    k = 0
    s_hi = float(s_iv.b)
    p_lo = float(p.a)
    q_hi = float(q.b)
    while True:
        ratio_iv = ((p + q + k) / (p + 1 + k)) * s_iv
        term = term * ratio_iv
        total_sum = total_sum + term
        k += 1
        if q_hi >= 1.0:
            r_bound = ((p_lo + q_hi + k) / (p_lo + 1.0 + k)) * s_hi
            next_ratio_iv = ((p + q + k) / (p + 1 + k)) * s_iv
        else:
            r_bound = s_hi
            next_ratio_iv = s_iv
        if r_bound < 0.99 and float(term.b) * r_bound / (1.0 - r_bound) < 1e-50:
            tail_iv = (term * next_ratio_iv) / (iv.mpf(1) - next_ratio_iv)
            total_sum = total_sum + iv.mpf([0, tail_iv.b])
            break
        if k > 50000:
            raise RuntimeError(f"Incomplete beta series did not converge: p={p}, q={q}")
    return pref * total_sum


def iv_inc_gamma_lower(a_num: int, u_iv, half_a: bool = True):
    """
    Rigorous outward-rounded interval enclosure of the lower incomplete gamma integral
        gamma(a, u) = int_0^u t^(a-1) e^(-t) dt = (u^a e^(-u) / a) * sum_{k=0}^inf u^k / (a+1)_k.
    Every term is strictly positive.
    """
    iv = mp.iv
    a = iv.mpf(a_num) / 2 if half_a else iv.mpf(a_num)
    pref = (u_iv ** a) * iv.exp(-u_iv) / a
    term = iv.mpf(1)
    total_sum = term
    k = 0
    u_hi = float(u_iv.b)
    a_lo = float(a.a)
    while True:
        k += 1
        term = term * u_iv / (a + k)
        total_sum = total_sum + term
        r_bound = u_hi / (a_lo + k + 1.0)
        if r_bound < 0.9 and float(term.b) * r_bound / (1.0 - r_bound) < 1e-50:
            next_ratio = u_iv / (a + k + 1)
            tail_iv = (term * next_ratio) / (iv.mpf(1) - next_ratio)
            total_sum = total_sum + iv.mpf([0, tail_iv.b])
            break
        if k > 50000:
            raise RuntimeError(f"Incomplete gamma series did not converge: a={a}")
    return pref * total_sum


def dual_G_and_deriv_iv(d, n: int, lam_iv, c_iv):
    """
    Rigorous 65-digit mpmath.iv enclosure of (G(a), G'(a)) at a = c^2.
    For sqrt(a) * r <= 4 * lam, i.e. r <= s0 = 4 * lam / c:
        psi(a r^2) = a r^2 / (8 lam),   d/da psi = r^2 / (8 lam).
    For r > s0:
        psi(a r^2) = c r - 2 lam,       d/da psi = r / (2 c).
    """
    iv = mp.iv
    a_iv = c_iv * c_iv
    s0 = (iv.mpf(4) * lam_iv) / c_iv

    if d == "inf":
        u0 = s0 * s0 / iv.mpf(2)
        p = iv.mpf(n) / 2
        Gp = iv.gamma(p)
        Gph = iv.gamma(p + iv.mpf("0.5"))

        g_p1 = iv_inc_gamma_lower(n + 2, u0, half_a=True)
        g_ph = iv_inc_gamma_lower(n + 1, u0, half_a=True)
        g_p = iv_inc_gamma_lower(n, u0, half_a=True)

        # E[R^2 * 1_{R <= s0}] = 2 * gamma(p+1, u0) / Gamma(p)
        in2 = iv.mpf(2) * g_p1 / Gp
        # E[R * 1_{R > s0}] = sqrt(2) * (Gamma(p+1/2) - gamma(p+1/2, u0)) / Gamma(p)
        out1 = iv.sqrt(2) * (Gph - g_ph) / Gp
        # P(R > s0) = (Gamma(p) - gamma(p, u0)) / Gamma(p)
        out0 = (Gp - g_p) / Gp
        pen = iv.mpf(n) / iv.mpf(4)
    else:
        assert float(s0.b) < 1.0, f"Threshold s0 >= 1 for d={d}, n={n}"
        t0 = s0 * s0
        p = iv.mpf(n) / 2
        q = iv.mpf(d - n) / 2
        B_pq = iv.gamma(p) * iv.gamma(q) / iv.gamma(p + q)
        B_ph_q = iv.gamma(p + iv.mpf("0.5")) * iv.gamma(q) / iv.gamma(p + q + iv.mpf("0.5"))

        Bt_p1_q = iv_inc_beta_lower(n + 2, d - n, t0, half_p=True, half_q=True)
        Bt_ph_q = iv_inc_beta_lower(n + 1, d - n, t0, half_p=True, half_q=True)
        Bt_p_q = iv_inc_beta_lower(n, d - n, t0, half_p=True, half_q=True)

        in2 = Bt_p1_q / B_pq
        out1 = (B_ph_q - Bt_ph_q) / B_pq
        out0 = (B_pq - Bt_p_q) / B_pq
        pen = iv.mpf(n) / iv.mpf(4 * d)

    G_val = a_iv * in2 / (iv.mpf(8) * lam_iv) + c_iv * out1 - iv.mpf(2) * lam_iv * out0 - pen * a_iv
    G_der = in2 / (iv.mpf(8) * lam_iv) + out1 / (iv.mpf(2) * c_iv) - pen
    return G_val, G_der


def check_row(row: dict):
    iv = mp.iv
    d, n = row["d"], row["n"]
    lam_q, c_q, claim_q = F(row["lam"]), F(row["c"]), F(row["claim"])
    if not (n >= 2 and F(0) < lam_q < F(1)):
        return False, None, "invalid parameters"

    lam_iv = frac_to_iv(lam_q)
    c1_iv = frac_to_iv(c_q * (1 - F(1, 10**6)))
    c2_iv = frac_to_iv(c_q * (1 + F(1, 10**6)))

    G1, dG1 = dual_G_and_deriv_iv(d, n, lam_iv, c1_iv)
    _, dG2 = dual_G_and_deriv_iv(d, n, lam_iv, c2_iv)

    if not (dG1.a >= 0):
        return False, None, "left stationarity bracket failed"
    if not (dG2.b <= 0):
        return False, None, "right stationarity bracket failed"

    N_iv = lam_iv + G1 + dG1 * (c2_iv * c2_iv - c1_iv * c1_iv)
    if not (N_iv.a > 0):
        return False, None, "non-positive denominator"

    bound_iv = (iv.mpf(1) - lam_iv) / N_iv
    claim_iv = frac_to_iv(claim_q)
    ok = bool(bound_iv.a >= claim_iv.b)
    return ok, bound_iv, "ok" if ok else "bound below claim"


def main() -> int:
    mp.mp.dps = 65
    mp.iv.dps = 65

    default_cert = Path(__file__).resolve().parent.parent / "data" / "certificate.json"
    cert_path = Path(sys.argv[1]) if len(sys.argv) > 1 else default_cert

    with open(cert_path, "r", encoding="utf-8") as fh:
        rows = json.load(fh)

    bad = 0
    for row in rows:
        ok, b_iv, msg = check_row(row)
        bad += int(not ok)
        lo_str = "None" if b_iv is None else f"{float(b_iv.a):.8f}"
        print(
            f"d={str(row['d']):>4} n={row['n']:>2}  "
            f"65-digit iv lower bound {lo_str} >= {row['claim']}  "
            f"{'PASS' if ok else 'REJECT: ' + msg}"
        )

    print(
        f"{len(rows) - bad}/{len(rows)} rows verified "
        f"(65-digit mpmath.iv outward rounding): {'ALL PASS' if not bad else f'{bad} REJECTED'}"
    )
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
