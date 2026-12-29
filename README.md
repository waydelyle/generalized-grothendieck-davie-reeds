# Closed-Form Davie-Reeds Lower Bounds for Generalized Grothendieck Constants K_G(d -> n)

Closed-form analytic lower bounds, exact rational certificates, 65-digit interval-arithmetic verifiers, and an explicit finite-matrix witness for generalized Grothendieck constants `K_G(d -> n)` (`2 <= n < d <= inf`) and the quaternionic Grothendieck constant `K_G^H`.

![Lower bounds on K_G(d -> 2) and K_G(inf -> n)](figures/kg_d_to_n_bounds.png)

## Key Results

1. **Resolution of Jop Briet's 2011 Open Problem (PhD Thesis, Sec. 3.6, p. 53):**
   For `x ~ Unif(S^{d-1})`, `r^2 = x_1^2 + ... + x_n^2`, `h = min(r / rho, 1)`, `beta = E[r h]`, `gamma = E[h^2]`, and `lambda = d rho beta / (2 n) < 1`, the vector-valued Davie-Reeds kernel `K(x, y) = d <x, y> - lambda delta(x, y)` yields the closed-form lower bound

   ```
   K_G(d -> n) >= (1 - lambda) / ( d * beta^2 / n + lambda * (1 - 2 * gamma) )
   ```

   for every `rho in (0, 1)` and `2 <= n < d` (and its Gaussian `d = inf` limit), strictly improving upon the Briet-Buhrman-Toner (2011) bound for every pair `2 <= n < d`.

2. **135 / 137 Rigorous Records Improved:**
   Across 137 parameter pairs in `data/certificate.json`, our certified lower bounds beat the strongest prior rigorous baselines on **135 / 137** pairs, including the December 2026 composition baseline updated with the 23 December 2026 `K_G^R >= 1.773437` bound (`teorth/optimizationproblems` PRs `#1481/#1531`).

3. **Quaternionic Grothendieck Constant `K_G^H >= 1.17839`:**
   Restricting to real matrices gives `K_G^H >= K_G(inf -> 4) >= 1.17839` (closed form `1.17849123`), improving upon Eriksson's 10 December 2026 record `1.13420` by `+0.04419` and the updated composition bound `1.167514` by `+0.01088`, and closing `54.84%` (certified; `54.96%` closed form, `~54.9%`) of the remaining `[32/(9 pi), 1.2167864]` Friedland-Lai-Lim gap.

4. **Sharper Large-`n` Asymptotics:**
   A 4-line corollary proves `K_G(inf -> n) >= 1 + 1/n - O(n^{-3/2} sqrt(ln n))`, sharpening Eriksson's `O(n^{-7/6})` rate.

5. **Explicit `1152 x 1152` Finite-Matrix Witness for `K_G(3 -> 2)`:**
   Integrating the kernel over `24 x 48 = 1152` equal-area spherical cells on `S^2` at `rho = 41/100` yields an explicit `1152 x 1152` symmetric matrix certifying `K_G(3 -> 2) >= 1.094329` (and `>= 1.094327 > 1.094320` after rounding entries to rationals with denominator `10^{12}`), beating Hughes's 11 December 2026 finite-matrix Lean 4 bound `1.09336` in addition to the continuous kernel bound `1.09804`.

6. **Exact Zero-Float Rational Showcase:**
   At `rho = 4/11`, exact rational polynomial integration proves `K_G(4 -> 2) >= 12125289 / 10520000 = 1.152594011...`.

## Headline Table

| Constant | Certified | Closed Form | Best Prior Rigorous | Prior Uncertified Numerics |
|---|---|---|---|---|
| `K_G(3 -> 2)` | **1.09804** | 1.09814032 | 1.093360 (Hughes, Lean 4, Dec 2026) | 1.1028 (DVP 2025) |
| `K_G(4 -> 2)` | **1.15249** | 1.15259403 | 1.125000 (BBT 2011) | 1.1741 (DVP 2025) |
| `K_G(5 -> 2)` | **1.18695** | 1.18705345 | 1.152810 (BBT 2011) | 1.1540 (DVP 2025) |
| `K_G(6 -> 2)` | **1.21067** | 1.21077364 | 1.171875 (BBT 2011) | 1.1846 (DVP 2025) |
| `K_G(7 -> 2)` | **1.22798** | 1.22808046 | 1.185747 (BBT 2011) | 1.2139 (DVP 2025) |
| `K_G(8 -> 2)` | **1.24115** | 1.24125787 | 1.196289 (BBT 2011) | 1.2251 (DVP 2025) |
| `K_G(4 -> 3)` | **1.05307** | 1.05317332 | 1.042010 (composition) | |
| `K_G(inf -> 3)` | **1.23246** | 1.23256797 | 1.227177 (composition); 1.18104 (Eriksson) | |
| `K_G(inf -> 4)` (`K_G^H`) | **1.17839** | 1.17849123 | 1.167514 (composition); 1.13420 (Eriksson) | |
| `K_G(inf -> 8)` | **1.09424** | 1.09434595 | 1.072022 (composition); 1.06548 (Eriksson) | |
| `K_G(inf -> 16)` | **1.04960** | 1.04970586 | 1.032030 (Eriksson Dec 2026) | |
| `K_G(inf -> 32)` | **1.02593** | 1.02603245 | 1.015770 (Eriksson Dec 2026) | |

## Repository Structure

```
.
├── paper/
│   └── proof.md                    # Complete analytic proof, asymptotic corollary, and finite-matrix theorem
├── data/
│   ├── certificate.json            # 137 rational parameter certificates (d, n, rho, lam, c, bound, claim)
│   └── comparison.csv              # 137-row comparison against December 2026 rigorous and numerical baselines
├── verification/
│   ├── verify_exact.py             # Zero-float stdlib rational verifier (49/49 even pairs + K_G(4->2) showcase)
│   ├── verify_dual.py              # 65-digit mpmath.iv outward-rounded dual verifier (137/137 pairs)
│   └── verify_finite_k32.py        # 65-digit mpmath.iv verifier for the 1152 x 1152 K_G(3->2) matrix witness
├── figures/
│   ├── kg_d_to_n_bounds.png        # Comparison plot for K_G(d -> 2) and K_G(inf -> n)
│   └── plot_bounds.py              # Reproducible figure script
├── .zenodo.json                    # Zenodo metadata
├── requirements.txt                # Verification dependency (mpmath)
├── SHA256SUMS                      # File integrity manifest
└── LICENSE                         # MIT License
```

## Quick Verification

Install `mpmath` (only needed for the 65-digit interval verifiers; `verify_exact.py` uses Python standard library only):

```bash
pip install -r requirements.txt
```

Run all three standalone verifiers from the repository root:

```bash
python3 verification/verify_exact.py       # 49/49 even pairs + K_G(4->2) = 12125289/10520000 (zero floats)
python3 verification/verify_dual.py        # 137/137 pairs in 65-digit mpmath.iv outward-rounded arithmetic
python3 verification/verify_finite_k32.py  # 1152 x 1152 finite-matrix witness K_G(3->2) >= 1.094329 (rational >= 1.094320)
shasum -a 256 -c SHA256SUMS                # Verify file integrity
```

## Credits and Prior Work

This work builds directly on foundational results and recent records by:

- **Jop Briet** (2011 PhD Thesis, Section 3.6, p. 53) and **J. Briet, H. Buhrman, and B. Toner** (2011, `arXiv:0901.2009`)
- **A. M. Davie** (1984) and **J. A. Reeds** (1991)
- **S. Friedland, M. Lai, and L.-H. Lim** (`arXiv:2212.00208`)
- **S. Designolle, T. Vertesi, and S. Pokutta** (*Phys. Rev. A* 2025, `arXiv:2409.03739`)
- **E. Bene and T. Vertesi** (September 2026, `arXiv:2609.35399`)
- **Lluis Eriksson** (10 December 2026, `grothendieck-quaternionic-all-m`)
- **Hughes** (11 December 2026, `icosahedral-bloch-planar-grothendieck-bound`)
- **`teorth/optimizationproblems` PRs `#1481` and `#1531`** (23 December 2026, `K_G^R >= 1.773437`)

## License

MIT License (Copyright 2026 Wayde Lyle). See [LICENSE](LICENSE).
