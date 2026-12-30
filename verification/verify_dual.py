#!/usr/bin/env python3
"""
Rigorous 65-digit outward-rounded interval-arithmetic dual verifier (mpmath.iv).

Verifies all 137 certified lower bounds in data/certificate.json (both finite d and d = inf)
directly from the concave dual upper bound, together with strict JSON/CSV/metadata/prose
checks shared with verification/verify_exact.py.
"""

from __future__ import annotations

import argparse
import copy
from fractions import Fraction as F
import importlib.util
from pathlib import Path
import sys
from types import ModuleType
from typing import Any, Dict, Sequence, Tuple

import mpmath as mp


def _load_verify_exact() -> ModuleType:
    mod_path = Path(__file__).resolve().parent / "verify_exact.py"
    spec = importlib.util.spec_from_file_location("_shared_verify_exact", mod_path)
    if spec is None or spec.loader is None:
        raise ValueError(f"Unable to load sibling verify_exact.py at {mod_path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


ve = _load_verify_exact()
_require = ve._require


def frac_to_iv(q: F):
    """Exact outward-rounded mpmath.iv enclosure of a Python Fraction."""
    _require(isinstance(q, F), f"Expected Fraction, got {type(q).__name__}")
    return mp.iv.mpf(q.numerator) / mp.iv.mpf(q.denominator)


def iv_inc_beta_lower(p_num: int, q_num: int, s_iv, half_p: bool = True, half_q: bool = True):
    """
    Rigorous outward-rounded interval enclosure of B_s(p, q) = int_0^s t^(p-1) (1-t)^(q-1) dt
    using the strictly positive-term hypergeometric representation (DLMF 8.17.8).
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
            raise ValueError(f"Incomplete beta series did not converge: p={p}, q={q}")
    return pref * total_sum


def iv_inc_gamma_lower(a_num: int, u_iv, half_a: bool = True):
    """Rigorous outward-rounded interval enclosure of lower incomplete gamma integral."""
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
            raise ValueError(f"Incomplete gamma series did not converge: a={a}")
    return pref * total_sum


def dual_G_and_deriv_iv(d: Any, n: int, lam_iv, c_iv):
    """Rigorous 65-digit mpmath.iv enclosure of (G(a), G'(a)) at a = c^2."""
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

        in2 = iv.mpf(2) * g_p1 / Gp
        out1 = iv.sqrt(2) * (Gph - g_ph) / Gp
        out0 = (Gp - g_p) / Gp
        pen = iv.mpf(n) / iv.mpf(4)
    else:
        _require(float(s0.b) < 1.0, f"Threshold s0 >= 1 for d={d}, n={n}")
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


def check_row(row: Dict[str, Any]) -> Tuple[bool, Any, str]:
    iv = mp.iv
    parsed = ve.validate_certificate_row(row, f"row(d={row.get('d')}, n={row.get('n')})")
    d, n = parsed["d"], parsed["n"]
    lam_q, c_q, rec_bound_q, claim_q = (
        parsed["lam"],
        parsed["c"],
        parsed["bound"],
        parsed["claim"],
    )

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
    rec_bound_iv = frac_to_iv(rec_bound_q)
    if not bool(bound_iv.a >= claim_iv.b):
        return False, bound_iv, "bound below claim"
    if abs(float(bound_iv.a) - float(rec_bound_iv.a)) > 2e-8:
        return False, bound_iv, "recorded bound diverges from interval enclosure"
    return True, bound_iv, "ok"


def verify_repository_dual(
    repo_root: Path,
    cert_path: Path | None = None,
    *,
    verbose: bool = True,
    check_repo_extras: bool = True,
) -> Dict[str, Any]:
    mp.mp.dps = 65
    mp.iv.dps = 65

    cpath = cert_path if cert_path is not None else (repo_root / "data" / "certificate.json")
    rows = ve.load_and_validate_certificate_rows(cpath, require_full_count=True)

    bad = 0
    for row in rows:
        ok, b_iv, msg = check_row(row)
        bad += int(not ok)
        if verbose:
            lo_str = "None" if b_iv is None else f"{float(b_iv.a):.8f}"
            print(
                f"d={str(row['d']):>4} n={row['n']:>2}  "
                f"65-digit iv lower bound {lo_str} >= {row['claim']}  "
                f"{'PASS' if ok else 'REJECT: ' + msg}"
            )

    _require(bad == 0, f"{bad}/{len(rows)} rows failed 65-digit interval verification")

    actual_cert_sha = ve.sha256_file(cpath)
    _require(
        actual_cert_sha == ve.EXPECTED_CERT_SHA256,
        f"{cpath}: certificate SHA-256 mismatch ({actual_cert_sha} != {ve.EXPECTED_CERT_SHA256})",
    )

    if check_repo_extras:
        ve.load_and_validate_comparison_csv(repo_root / "data" / "comparison.csv", rows)
        zenodo = ve.validate_zenodo_json(repo_root / ".zenodo.json")
        ve.validate_prose_files(repo_root)
        if verbose:
            print(
                f"[PASS] Repo metadata/CSV/prose checks OK "
                f"(137 CSV rows, ORCID {zenodo['creators'][0]['orcid']})"
            )

    if verbose:
        print(
            f"{len(rows) - bad}/{len(rows)} rows verified "
            f"(65-digit mpmath.iv outward rounding): ALL PASS"
        )

    return {"rows": rows}


def run_selftest(repo_root: Path, cert_path: Path | None = None) -> int:
    print("[SELFTEST] Pre-validating clean shipped baseline (all 137 rows)...")
    res = verify_repository_dual(
        repo_root, cert_path=cert_path, verbose=False, check_repo_extras=True
    )
    rows = res["rows"]

    # Negative controls on finite-d and d=inf rows
    r_fin = copy.deepcopy(rows[0])  # d=3, n=2
    r_fin["bound"] = "1.09820000"
    r_fin["claim"] = "1.09820"
    ok, _, _ = check_row(r_fin)
    _require(not ok, "Dual selftest failed: inflated finite-d claim unexpectedly passed")

    r_inf = copy.deepcopy(next(r for r in rows if r["d"] == "inf" and r["n"] == 4))
    r_inf["bound"] = "1.18000000"
    r_inf["claim"] = "1.18000"
    ok_inf, _, _ = check_row(r_inf)
    _require(not ok_inf, "Dual selftest failed: inflated d=inf claim unexpectedly passed")

    r_bad_bound = copy.deepcopy(rows[0])
    r_bad_bound["bound"] = "1.09814999"
    ok_b, _, _ = check_row(r_bad_bound)
    _require(not ok_b, "Dual selftest failed: tampered bound unexpectedly passed")

    print("[PASS] ALL VERIFY_DUAL SELFTESTS PASSED (137/137 baseline + negative controls).")
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Rigorous 65-digit mpmath.iv dual verifier for K_G(d -> n)."
    )
    parser.add_argument(
        "cert_path",
        nargs="?",
        type=Path,
        default=None,
        help="Optional path to certificate.json (defaults to <repo-root>/data/certificate.json).",
    )
    parser.add_argument(
        "--repo-root",
        type=Path,
        default=None,
        help="Path to repository root (defaults to parent of verification/).",
    )
    parser.add_argument(
        "--selftest",
        action="store_true",
        help="Pre-validate all 137 shipped rows cleanly, then run negative-control selftests.",
    )
    args = parser.parse_args(argv)

    repo_root, cpath, check_extras = ve.resolve_cli_paths(
        Path(__file__), args.repo_root, args.cert_path
    )
    if args.selftest:
        return run_selftest(repo_root, cert_path=cpath)
    verify_repository_dual(repo_root, cpath, verbose=True, check_repo_extras=check_extras)
    return 0


if __name__ == "__main__":
    sys.exit(main())
