#!/usr/bin/env python3
"""
Exact zero-float rational verifier for generalized Grothendieck lower bounds K_G(d -> n).

Uses only Python standard library fractions.Fraction and exact integer arithmetic (no floats,
no pi, no external packages). Covers:
  1. Direct exact polynomial verification of K_G(4 -> 2) >= 12125289/10520000 at rho = 4/11.
  2. Dual concavity-bracket verification of all 49 rows in data/certificate.json with even d,
     even n, and d <= 100.

For even d > n >= 2, t = r^2 ~ Beta(p, q) with positive integers p = n/2, q = (d - n)/2 has
polynomial density C * t^(p-1) * (1 - t)^(q-1), so all truncated radial moments on [0, s0^2]
and [s0^2, 1] evaluate to exact rational numbers for rational parameters (lam, c).

Because G(a) = E[psi(a r^2)] - n a / (4 d) is concave in a = c^2, checking G'(a1) >= 0 >= G'(a2)
proves sup_{a >= 0} G(a) <= G(a1) + G'(a1) * (a2 - a1), yielding a rigorous rational lower bound
K_G(d -> n) >= (1 - lam) / (lam + G(a1) + G'(a1) * (a2 - a1)).
"""

import json
import sys
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path


def exact_closed_form_even(d: int, n: int, rho: F):
    """Exact rational evaluation of beta, gamma, lam, and the Davie-Reeds bound for even d, n."""
    assert d % 2 == 0 and n % 2 == 0 and 2 <= n < d
    assert F(0) < rho < F(1)
    p, q = n // 2, (d - n) // 2
    norm = F(factorial(p + q - 1), factorial(p - 1) * factorial(q - 1))
    s = rho * rho

    int_t_low = F(0)
    int_r_high = F(0)
    int_1_high = F(0)
    for j in range(q):
        coeff = F((-1) ** j * comb(q - 1, j))
        m = p - 1 + j
        int_t_low += coeff * (s ** (m + 2)) / F(m + 2)
        int_r_high += coeff * F(2, 2 * m + 3) * (F(1) - rho ** (2 * m + 3))
        int_1_high += coeff * (F(1) - s ** (m + 1)) / F(m + 1)

    beta = norm * (int_t_low / rho + int_r_high)
    gamma = norm * (int_t_low / s + int_1_high)
    lam = F(d, 2 * n) * rho * beta
    assert F(0) < lam < F(1)
    denom = F(d, n) * beta * beta + lam * (F(1) - F(2) * gamma)
    assert denom > 0
    return beta, gamma, lam, (F(1) - lam) / denom


def dual_G_and_deriv_even(d: int, n: int, lam: F, c: F):
    """Exact rational G(c^2) and G'(c^2) for even d > n >= 2."""
    p, q = n // 2, (d - n) // 2
    norm = F(factorial(p + q - 1), factorial(p - 1) * factorial(q - 1))
    s0 = min(4 * lam / c, F(1))
    a = c * c

    def moment(k2: int, lo: F, hi: F) -> F:
        tot = F(0)
        for j in range(q):
            e = 2 * (p + j) + k2
            tot += (-1) ** j * comb(q - 1, j) * F(2, e) * (hi ** e - lo ** e)
        return norm * tot

    assert moment(0, F(0), F(1)) == 1
    in2 = moment(2, F(0), s0)
    out1 = moment(1, s0, F(1))
    out0 = moment(0, s0, F(1))
    val = a * in2 / (8 * lam) + c * out1 - 2 * lam * out0 - F(n, 4 * d) * a
    der = in2 / (8 * lam) + out1 / (2 * c) - F(n, 4 * d)
    return val, der


def check_row(row: dict):
    d, n = row["d"], row["n"]
    lam, c, claim = F(row["lam"]), F(row["c"]), F(row["claim"])
    if not (F(0) < lam < F(1)):
        return False, None
    c1 = c * (1 - F(1, 10**6))
    c2 = c * (1 + F(1, 10**6))
    v1, g1 = dual_G_and_deriv_even(d, n, lam, c1)
    _, g2 = dual_G_and_deriv_even(d, n, lam, c2)
    if not (g1 >= 0 >= g2):
        return False, None
    denom = lam + v1 + g1 * (c2 * c2 - c1 * c1)
    if denom <= 0:
        return False, None
    bound = (1 - lam) / denom
    return bound >= claim, bound


def main() -> int:
    default_cert = Path(__file__).resolve().parent.parent / "data" / "certificate.json"
    cert_path = Path(sys.argv[1]) if len(sys.argv) > 1 else default_cert

    # 1. Explicit closed-form rational showcase: K_G(4 -> 2) at rho = 4/11
    beta42, gamma42, lam42, bound42 = exact_closed_form_even(4, 2, F(4, 11))
    expected_42 = F(12125289, 10520000)
    assert bound42 == expected_42, f"Mismatch: {bound42} != {expected_42}"
    print(
        f"Exact showcase K_G(4 -> 2) at rho=4/11: "
        f"{bound42.numerator}/{bound42.denominator} = "
        f"{bound42.numerator * 10**9 // bound42.denominator / 10**9:.9f} PASS"
    )

    # 2. All 49 even-dimension rows in certificate.json (d <= 100)
    with open(cert_path, "r", encoding="utf-8") as fh:
        all_rows = json.load(fh)

    rows = [
        r for r in all_rows
        if r["d"] != "inf" and r["d"] <= 100 and r["d"] % 2 == 0 and r["n"] % 2 == 0
    ]

    bad = 0
    for r in rows:
        ok, bound = check_row(r)
        bad += int(not ok)
        b_str = "None" if bound is None else f"{bound.numerator * 10**9 // bound.denominator / 10**9:.9f}"
        print(
            f"d={r['d']:>3} n={r['n']:>2}  exact rational bound {b_str} >= {r['claim']}  "
            f"{'PASS' if ok else 'REJECT'}"
        )

    print(f"{len(rows)} even-dimension rows verified: {'ALL PASS' if not bad else f'{bad} REJECTED'}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
