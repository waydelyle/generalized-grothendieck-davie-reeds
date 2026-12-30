#!/usr/bin/env python3
"""
Rigorous 65-digit interval-arithmetic verifier for an explicit 1152 x 1152 finite symmetric
matrix witness certifying K_G(3 -> 2) >= 1.094329 (and its 10^-12 rational rounding certifying
K_G(3 -> 2) >= 1.094327 > 1.094320 > 1.09336), together with repository metadata/data checks.
"""

from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path
import sys
from types import ModuleType
from typing import Sequence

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


def iv_asin(x_iv):
    """Rigorous outward-rounded arcsin(x) on [-1, 1] certified via monotonicity of iv.sin."""
    iv = mp.iv
    eps = mp.mpf("1e-55")
    lo = mp.asin(mp.mpf(x_iv.a)) - eps
    hi = mp.asin(mp.mpf(x_iv.b)) + eps
    _require(bool(iv.sin(iv.mpf(lo)).b <= x_iv.a), "iv_asin lower enclosure check failed")
    _require(bool(iv.sin(iv.mpf(hi)).a >= x_iv.b), "iv_asin upper enclosure check failed")
    return iv.mpf([lo, hi])


def F_sin_frac(num: int, den: int):
    """Exact antiderivative int_0^{num/den} sqrt(1 - z^2) dz in 65-digit mpmath.iv."""
    _require(type(num) is int and type(den) is int and den > 0 and abs(num) <= den, "Invalid F_sin_frac arguments")
    iv = mp.iv
    if num == -den:
        return -iv.pi / 4
    if num == den:
        return iv.pi / 4
    z = iv.mpf(num) / den
    rad = iv.sqrt(iv.mpf(den * den - num * num)) / den
    return iv.mpf("0.5") * (z * rad + iv_asin(z))


def exact_k32_kernel_params_iv(rho_num: int, rho_den: int):
    """Exact 65-digit mpmath.iv enclosure of (lam, N_closed, N_dual) for d = 3, n = 2."""
    _require(
        type(rho_num) is int and type(rho_den) is int and 0 < rho_num < rho_den,
        f"rho_num/rho_den must be in (0, 1), got {rho_num!r}/{rho_den!r}",
    )
    iv = mp.iv
    rho = iv.mpf(rho_num) / rho_den
    u0 = iv.sqrt(iv.mpf(rho_den * rho_den - rho_num * rho_num)) / rho_den

    int_t_low = iv.mpf(2) / 3 - u0 + (u0 ** 3) / 3
    int_r_high = (u0 * rho + iv_asin(u0)) / 2
    beta = int_t_low / rho + int_r_high
    gamma = int_t_low / (rho * rho) + u0
    lam = iv.mpf(3) * rho * beta / 4
    _require(float(lam.b) < 1.0, f"Kernel parameter lam >= 1: {lam}")
    N_closed = iv.mpf(3) * beta * beta / 2 + lam * (iv.mpf(1) - iv.mpf(2) * gamma)

    c_star = iv.mpf(3) * beta
    c1 = c_star * (iv.mpf(1) - iv.mpf("1e-12"))
    c2 = c_star * (iv.mpf(1) + iv.mpf("1e-12"))

    def dual_G_and_der(c_iv):
        s0 = (iv.mpf(4) * lam) / c_iv
        u_cut = iv.sqrt(iv.mpf(1) - s0 * s0)
        in2 = iv.mpf(2) / 3 - u_cut + (u_cut ** 3) / 3
        out1 = (u_cut * s0 + iv_asin(u_cut)) / 2
        out0 = u_cut
        a_iv = c_iv * c_iv
        val = a_iv * in2 / (iv.mpf(8) * lam) + c_iv * out1 - iv.mpf(2) * lam * out0 - a_iv / 6
        der = in2 / (iv.mpf(8) * lam) + out1 / (iv.mpf(2) * c_iv) - iv.mpf(1) / 6
        return val, der

    G1, dG1 = dual_G_and_der(c1)
    _, dG2 = dual_G_and_der(c2)
    _require(bool(dG1.a >= 0 and dG2.b <= 0), "Dual stationarity bracket failed")
    N_dual = lam + G1 + dG1 * (c2 * c2 - c1 * c1)
    return lam, N_closed, N_dual


def finite_s2_val3_iv(nz: int, nphi: int, lam_iv):
    """Exact 65-digit mpmath.iv enclosure of omega_3(M) lower bound for nz x nphi S^2 cells."""
    _require(
        type(nz) is int and type(nphi) is int and nz >= 1 and nphi >= 1,
        f"nz and nphi must be positive ints, got nz={nz!r}, nphi={nphi!r}",
    )
    iv = mp.iv
    dz = iv.mpf(2) / nz
    dphi = iv.mpf(2) * iv.pi / nphi
    m = nz * nphi
    H = [[iv.mpf(0)] * 3 for _ in range(3)]

    for a in range(nz):
        n0 = 2 * a - nz
        n1 = 2 * (a + 1) - nz
        z_avg = iv.mpf(n0 + n1) / (2 * nz)
        r_avg = (F_sin_frac(n1, nz) - F_sin_frac(n0, nz)) / dz
        for b in range(nphi):
            p0 = b * dphi
            p1 = (b + 1) * dphi
            c_avg = (iv.sin(p1) - iv.sin(p0)) / dphi
            s_avg = (-iv.cos(p1) + iv.cos(p0)) / dphi
            v = [r_avg * c_avg, r_avg * s_avg, z_avg]
            nrm = iv.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
            u = [x / nrm for x in v]
            for r in range(3):
                for c in range(3):
                    H[r][c] += v[r] * u[c]

    fro2 = sum((H[r][c] / m) ** 2 for r in range(3) for c in range(3))
    return iv.mpf(3) * fro2 - lam_iv


def verify_witness(
    nz: int,
    nphi: int,
    rho_num: int,
    rho_den: int,
    claim_real: str,
    claim_rat: str,
    *,
    verbose: bool = True,
) -> None:
    iv = mp.iv
    _require(type(claim_real) is str and ve.DEC_STR_RE.match(claim_real) is not None, f"Invalid claim_real {claim_real!r}")
    _require(type(claim_rat) is str and ve.DEC_STR_RE.match(claim_rat) is not None, f"Invalid claim_rat {claim_rat!r}")
    m = nz * nphi
    lam, N_closed, N_dual = exact_k32_kernel_params_iv(rho_num, rho_den)
    val3 = finite_s2_val3_iv(nz, nphi, lam)

    ratio_real = val3 / N_dual
    _require(
        bool(ratio_real.a >= iv.mpf(claim_real).b),
        f"Real matrix bound {ratio_real} < {claim_real}",
    )

    Q = iv.mpf(10**12)
    err = iv.mpf(m * m) / (iv.mpf(2) * Q)
    ratio_rat = (val3 - err) / (N_dual + err)
    _require(
        bool(ratio_rat.a >= iv.mpf(claim_rat).b),
        f"Rational matrix bound {ratio_rat} < {claim_rat}",
    )

    cont_bound = (iv.mpf(1) - lam) / N_closed
    if verbose:
        print(f"Finite {m} x {m} S^2 cell-centroid matrix (nz={nz}, nphi={nphi}, rho={rho_num}/{rho_den}):")
        print(f"  Continuous kernel K_G(3 -> 2) >= {float(cont_bound.a):.8f}")
        print(f"  omega_3(M)                    >= {float(val3.a):.10f}")
        print(f"  omega_2(M) <= N_dual          <= {float(N_dual.b):.10f}")
        print(f"  Exact real matrix ratio       >= {float(ratio_real.a):.10f} >= {claim_real}  PASS")
        print(f"  10^-12 rational rounding      >= {float(ratio_rat.a):.10f} >= {claim_rat}  PASS")
        print(f"  Margin over Hughes (1.09336)   = +{float(ratio_rat.a) - 1.09336:.6f}")


def verify_all_finite_k32(repo_root: Path, *, verbose: bool = True) -> None:
    mp.mp.dps = 65
    mp.iv.dps = 65

    # Validate repository metadata, certificate, CSV, and prose
    cert_rows = ve.load_and_validate_certificate_rows(repo_root / "data" / "certificate.json")
    _require(
        ve.sha256_file(repo_root / "data" / "certificate.json") == ve.EXPECTED_CERT_SHA256,
        "certificate.json SHA-256 mismatch",
    )
    ve.load_and_validate_comparison_csv(repo_root / "data" / "comparison.csv", cert_rows)
    ve.validate_zenodo_json(repo_root / ".zenodo.json")
    ve.validate_prose_files(repo_root)

    # Primary 1152 x 1152 finite-matrix certificate at rho = 41/100
    verify_witness(24, 48, 41, 100, claim_real="1.094329", claim_rat="1.094320", verbose=verbose)
    # Comparison at continuous-optimum rho = 20819/50000
    verify_witness(24, 48, 20819, 50000, claim_real="1.094319", claim_rat="1.094317", verbose=verbose)
    if verbose:
        print("ALL FINITE-MATRIX WITNESSES PASS (65-digit mpmath.iv)")


def run_selftest(repo_root: Path) -> int:
    print("[SELFTEST] Pre-validating clean finite-matrix witnesses and repo baseline...")
    verify_all_finite_k32(repo_root, verbose=True)

    ve._expect_raises(
        "inflated real matrix claim",
        lambda: verify_witness(24, 48, 41, 100, claim_real="1.095000", claim_rat="1.094320", verbose=False),
    )
    ve._expect_raises(
        "inflated rational matrix claim",
        lambda: verify_witness(24, 48, 41, 100, claim_real="1.094329", claim_rat="1.094400", verbose=False),
    )
    ve._expect_raises(
        "invalid rho >= 1",
        lambda: exact_k32_kernel_params_iv(100, 100),
    )
    ve._expect_raises(
        "bool nz rejected",
        lambda: finite_s2_val3_iv(True, 48, mp.iv.mpf("0.24")),  # type: ignore[arg-type]
    )
    print("[PASS] ALL VERIFY_FINITE_K32 SELFTESTS PASSED.")
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Rigorous 65-digit interval-arithmetic finite-matrix verifier for K_G(3 -> 2)."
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
        help="Pre-validate shipped baseline and finite witnesses, then run negative controls.",
    )
    args = parser.parse_args(argv)
    repo_root = (
        args.repo_root.resolve()
        if args.repo_root is not None
        else Path(__file__).resolve().parent.parent
    )
    if args.selftest:
        return run_selftest(repo_root)
    verify_all_finite_k32(repo_root, verbose=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
