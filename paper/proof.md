# Closed-Form Davie-Reeds Lower Bounds for Generalized Grothendieck Constants K_G(d -> n)

## 1. Introduction and Summary of Results

For integers `2 <= n < d` (or `d = inf`), the generalized Grothendieck constant `K_G(d -> n)` is the supremum over all finite real matrices `M = (M_{ij})` of the ratio between the `d`-dimensional and `n`-dimensional vector correlation values:

```
K_G(d -> n) = sup_M  omega_d(M) / omega_n(M),
```

where `omega_k(M) = sup { sum_{i,j} M_{ij} <u_i, v_j> : u_i, v_j in S^{k-1} }`. In quantum information, `omega_d(M) / omega_n(M)` measures the maximal correlation Bell inequality (XOR game) violation achievable with `d`-dimensional unit vectors relative to `n`-dimensional unit vectors. For `n = 2`, Designolle, Vertesi, and Pokutta (*Phys. Rev. A* 2025, `arXiv:2409.03739`) interpret `K_G(d -> 2)` as the advantage of higher-dimensional quantum correlations over real qubit mechanics. For `d = inf` and `n = 4`, identifying the skew field of quaternions `H` with `R^4` via `Re(bar{p} q) = <p, q>_{R^4}` and restricting to real matrices yields the immediate inequality `K_G^H >= K_G(inf -> 4)` for the quaternionic Grothendieck constant.

In Section 3.6 (p. 53) of his 2011 PhD thesis, Jop Briet posed as an open problem whether the Davie-Reeds operator (Davie 1984; Reeds 1991) can improve lower bounds on the generalized Grothendieck constants `K_G(q -> r)` for parameter pairs other than `(inf, 1)`. We resolve this problem affirmatively for every pair `2 <= n < d` (including `d = inf`), obtaining a closed-form analytic lower bound that strictly exceeds the Briet-Buhrman-Toner (2011) bound for every `2 <= n < d`.

Our main verified consequences are:

1. **135 / 137 rigorous records improved:** Across 137 tested `(d, n)` pairs (`2 <= n < d <= inf`), our certified lower bounds beat the strongest prior rigorous baseline (including Briet-Buhrman-Toner 2011, Hughes 2026, Eriksson 2026, and the December 2026 composition baseline `K_G(d) / K_G(n)` updated with the 23 December 2026 `K_G^R >= 1.773437` bound from `teorth/optimizationproblems` PRs `#1481/#1531`) on 135 pairs. The remaining two pairs are `(inf, 2)` (which reproduces Davie's 1984 complex constant `1.33807035`) and `(100, 3)` (undetermined relative to the proxy baseline using the `d = inf` value of `K_G^R`).
2. **Quaternionic Grothendieck constant:** `K_G^H >= K_G(inf -> 4) >= 1.17839` (closed form `1.17849123`), surpassing Eriksson's 10 December 2026 record `1.13420` by `+0.04419` and the December 2026 composition bound `1.167514` by `+0.01088`. Relative to the Friedland-Lai-Lim upper bound `K_G^H <= 1.2167864` (`arXiv:2212.00208`) and Grothendieck's `32/(9 pi) = 1.1317685` baseline, this closes `54.84%` (certified; `54.96%` closed form, or `~54.9%`) of the gap.
3. **Sharper large-`n` asymptotics:** A 4-line corollary proves `K_G(inf -> n) >= 1 + 1/n - O(n^{-3/2} sqrt(ln n))`, sharpening Eriksson's `O(n^{-7/6})` convergence rate to the optimal leading constant `1`.
4. **Explicit finite-matrix witness for `K_G(3 -> 2)`:** Discretizing our kernel on `24 x 48 = 1152` equal-area spherical cells on `S^2` yields an explicit `1152 x 1152` symmetric matrix certifying `K_G(3 -> 2) >= 1.094329` (and `>= 1.094327 > 1.094320` after rounding entries to rationals with denominator `10^{12}`), beating Hughes's 11 December 2026 finite-matrix Lean 4 bound `1.09336` with an explicit finite matrix in addition to our continuous bound `1.09804`.
5. **Exact zero-float rational showcase:** At `d = 4, n = 2, rho = 4/11`, exact rational arithmetic yields `K_G(4 -> 2) >= 12125289 / 10520000 = 1.152594011...`.

---

## 2. Main Theorem and Analytic Proof

### Theorem 1 (Vector-Valued Davie-Reeds Lower Bound)

Let `2 <= n < d`, let `x` be uniformly distributed on the unit sphere `S^{d-1}`, and let `r = sqrt(x_1^2 + ... + x_n^2)`. For any threshold `rho in (0, 1)`, define

```
h(r)   = min(r / rho, 1),
beta   = E[r * h(r)],
gamma  = E[h(r)^2],
lambda = d * rho * beta / (2 n).
```

If `lambda < 1`, then

```
K_G(d -> n) >= (1 - lambda) / ( d * beta^2 / n + lambda * (1 - 2 * gamma) ).
```

In the Gaussian limit `d -> inf`, let `Z ~ N(0, I_n)` and `R = ||Z||_2`. For any `rho_tilde > 0`, set `h(R) = min(R / rho_tilde, 1)`, `beta_tilde = E[R * h(R)]`, `gamma = E[h(R)^2]`, and `lambda = rho_tilde * beta_tilde / (2 n)`. If `lambda < 1`, then

```
K_G(inf -> n) >= (1 - lambda) / ( beta_tilde^2 / n + lambda * (1 - 2 * gamma) ).
```

### Proof

Equip `S^{d-1}` with its normalized rotation-invariant probability measure `sigma` and consider the Davie-Reeds kernel operator

```
K(x, y) = d * <x, y> - lambda * delta(x, y)
```

acting on bounded measurable functions `f, g : S^{d-1} -> B^n` (where `B^n` is the closed Euclidean unit ball in `R^n`) via

```
<f, K g> = d * E_{x,y}[ <x, y> * <f(x), g(y)> ] - lambda * E_x[ <f(x), g(x)> ].
```

**Step 1 (Lower bound on the `d`-dimensional value).**
Evaluating `<u, K v>` on the identity map `u(x) = v(x) = x in S^{d-1}` yields

```
<u, K v> = d * E_{x,y}[ <x, y>^2 ] - lambda * E_x[ ||x||^2 ] = d * (1 / d) - lambda = 1 - lambda.
```

(When `lambda <= 1/2`, the operator `K` has eigenvalues `1 - lambda` on linear harmonics and `-lambda` on the orthogonal complement, so `(1 - lambda) I - K >= 0` certifies that `1 - lambda` is the exact `d`-dimensional value.)

**Step 2 (Polarization of the `n`-dimensional value).**
For arbitrary measurable maps `f, g : S^{d-1} -> B^n`, define `p = (f + g) / 2` and `q = (f - g) / 2`, together with the `d x n` matrices `H = E[x p(x)^T]` and `Q = E[x q(x)^T]`. By the parallelogram identity,

```
||p(x)||^2 + ||q(x)||^2 = (||f(x)||^2 + ||g(x)||^2) / 2 <= 1   pointwise on S^{d-1}.
```

Expanding `<f, K g>` in terms of `p` and `q` gives

```
<f, K g> = d * ||H||_F^2 - d * ||Q||_F^2 - lambda * E[||p||^2] + lambda * E[||q||^2].
```

Using `||Q||_F^2 >= 0` and `||q(x)||^2 <= 1 - ||p(x)||^2` pointwise, we obtain

```
<f, K g> <= lambda + d * ||H||_F^2 - 2 * lambda * E[||p||^2].
```

(Note that the pointwise inequality `||p||^2 + ||q||^2 <= 1` is tight for `n >= 2` because `q(x)` can be chosen orthogonal to `p(x)` with `||q(x)|| = sqrt(1 - ||p(x)||^2)`; for `n = 1` the stronger scalar constraint `|p| + |q| <= 1` yields the classical Davie-Reeds formula.)

**Step 3 (Fenchel linearization and pointwise maximization).**
By quadratic Fenchel duality, `d * ||H||_F^2 = max_{W in R^{d x n}} ( <W, H>_F - ||W||_F^2 / (4 d) )`. Substituting `H = E[x p(x)^T]` and interchanging the supremum over `W` with the supremum over measurable `p : S^{d-1} -> B^n`:

```
<f, K g> <= lambda + sup_{W in R^{d x n}} { E_x[ max_{||p|| <= 1} ( <W^T x, p> - 2 * lambda * ||p||^2 ) ] - ||W||_F^2 / (4 d) }.
```

For each `x`, the inner maximization depends only on `z = ||W^T x||^2` and is achieved by choosing `p` parallel to `W^T x` with norm `s = min(sqrt(z) / (4 lambda), 1)`. This defines the scalar function

```
psi(z) = max_{0 <= s <= 1} ( sqrt(z) * s - 2 * lambda * s^2 )
       = z / (8 * lambda)      if sqrt(z) <= 4 * lambda,
         sqrt(z) - 2 * lambda  if sqrt(z) > 4 * lambda.
```

Hence

```
<f, K g> <= lambda + sup_{W in R^{d x n}} { E_x[ psi(||W^T x||^2) ] - ||W||_F^2 / (4 d) }.
```

**Step 4 (Concavity and rotational symmetrization).**
Direct differentiation shows that `psi` is continuously differentiable on `[0, inf)` with derivative

```
psi'(z) = 1 / (8 * lambda)      if sqrt(z) <= 4 * lambda,
          1 / (2 * sqrt(z))     if sqrt(z) > 4 * lambda,
```

which is continuous and non-increasing on `[0, inf)`. Therefore `psi` is concave on `[0, inf)`.

Let `A_1, ..., A_n >= 0` be the squared singular values of `W in R^{d x n}`. By rotational invariance of the uniform measure on `S^{d-1}`, the random variable `||W^T x||^2` has the same distribution as `sum_{i=1}^n A_i x_i^2`, and `||W||_F^2 = sum_{i=1}^n A_i`. Thus the objective

```
Phi(A_1, ..., A_n) = E_x[ psi( sum_{i=1}^n A_i x_i^2 ) ] - (1 / (4 d)) * sum_{i=1}^n A_i
```

is concave and permutation-symmetric in `(A_1, ..., A_n) in [0, inf)^n`. By Jensen's inequality averaged over all `n!` coordinate permutations, `Phi(A_1, ..., A_n) <= Phi(a, ..., a)` where `a = (1/n) sum_{i=1}^n A_i`. Consequently, the global supremum over all `W in R^{d x n}` reduces to the one-dimensional concave maximization problem

```
sup_{a >= 0} G(a),   where   G(a) = E[ psi(a * r^2) ] - (n / (4 d)) * a,   r^2 = x_1^2 + ... + x_n^2.
```

**Step 5 (Exact stationarity and closed form).**
Writing `a = c^2` (`c > 0`), the derivative of `G` is

```
G'(c^2) = E[ r^2 * psi'(c^2 r^2) ] - n / (4 d)
        = (1 / (8 lambda)) * E[ r^2 * 1_{c r <= 4 lambda} ] + (1 / (2 c)) * E[ r * 1_{c r > 4 lambda} ] - n / (4 d).
```

Choose `c = 2 d beta / n`. Since `lambda = d rho beta / (2 n)`, we have `4 lambda / c = rho`, so the cutoff condition `c r <= 4 lambda` becomes `r <= rho`. Substituting `4 lambda = rho c` into `G'(c^2)`:

```
G'(c^2) = (1 / (2 c)) * E[ (r^2 / rho) * 1_{r <= rho} + r * 1_{r > rho} ] - n / (4 d)
        = (1 / (2 c)) * E[ r * h(r) ] - n / (4 d)
        = beta / (2 c) - n / (4 d)
        = 0.
```

Since `G` is concave on `[0, inf)`, `a^* = c^2` is a global maximizer. Evaluating `lambda + G(c^2)` using `c = 2 d beta / n` and `4 lambda = rho c`:

```
lambda + G(c^2)
  = lambda + (c^2 / (8 lambda)) * E[ r^2 * 1_{r <= rho} ] + c * E[ r * 1_{r > rho} ] - 2 lambda * P(r > rho) - (n / (4 d)) * c^2
  = lambda + (c / 2) * E[ (r^2 / rho) * 1_{r <= rho} ] + c * E[ r * 1_{r > rho} ] - 2 lambda * P(r > rho) - d * beta^2 / n.
```

Now note that

```
(c / 2) * E[ (r^2 / rho) * 1_{r <= rho} ] + c * E[ r * 1_{r > rho} ]
  = c * E[ r * h(r) ] - (c / 2) * E[ (r^2 / rho) * 1_{r <= rho} ]
  = c * beta - 2 lambda * E[ (r / rho)^2 * 1_{r <= rho} ],
```

and `c * beta = 2 d beta^2 / n`, while `E[(r / rho)^2 * 1_{r <= rho}] + P(r > rho) = E[h(r)^2] = gamma`. Combining terms yields

```
N = lambda + G(c^2) = d * beta^2 / n + lambda * (1 - 2 * gamma).
```

Thus `<f, K g> <= N` for every pair of measurable maps `f, g : S^{d-1} -> B^n`.

**Step 6 (Passage to finite matrices and the `d -> inf` limit).**
Partition `S^{d-1}` into `m` measurable cells `C_1, ..., C_m` of diameter at most `eps`, with measures `mu_i = sigma(C_i)` and exact cell centroids `bar_x_i = (1 / mu_i) int_{C_i} x dsigma(x)`. Define the `m x m` real symmetric matrix

```
M_{ij} = d * mu_i * mu_j * <bar_x_i, bar_x_j> - lambda * mu_i * delta_{ij}.
```

For any finite unit vectors `a_1, ..., a_m, b_1, ..., b_m in S^{n-1}`, the piecewise-constant maps `f(x) = a_i` on `C_i` and `g(y) = b_j` on `C_j` satisfy

```
sum_{i,j=1}^m M_{ij} <a_i, b_j> = <f, K g> <= N,
```

so `omega_n(M) <= N` rigorously for every partition. Choosing unit vectors `u_i = v_i = bar_x_i / ||bar_x_i|| in S^{d-1}` gives `||bar_x_i|| >= 1 - eps^2 / 2` and therefore `omega_d(M) >= (1 - eps^2 / 2)^2 - lambda`. Letting `eps -> 0` establishes `K_G(d -> n) >= (1 - lambda) / N`. Taking `rho = rho_tilde / sqrt(d)` and letting `d -> inf` yields the Gaussian statement (`d * r^2 -> chi_n^2`), since `K_G(inf -> n) = sup_{d > n} K_G(d -> n)`. QED.

---

## 3. Strict Improvement over Briet-Buhrman-Toner and Large-`n` Asymptotic Corollary

### Proposition 1 (Strict Improvement for Every `2 <= n < d`)

As `rho -> 0^+`, we have `beta = E[r] - O(rho^{n+1})`, `gamma = 1 - O(rho^n)`, and `lambda = (d E[r] / (2 n)) * rho + O(rho^{n+2})`. Let `B = d E[r]^2 / n < 1`, so that `1 / B` is the Briet-Buhrman-Toner (2011) lower bound. Then

```
(1 - lambda) / (d * beta^2 / n + lambda * (1 - 2 * gamma))
  = (1 - lambda) / (B - lambda + O(rho^{n+1}))
  = (1 / B) * (1 + ((1 - B) / B) * lambda + O(rho^2)),
```

which strictly exceeds `1 / B` for all sufficiently small `rho > 0`. Hence Theorem 1 strictly improves upon Briet-Buhrman-Toner for every pair `2 <= n < d`, answering Jop Briet's 2011 PhD Thesis (Section 3.6, p. 53) open problem affirmatively in full generality.

### Corollary 1 (Sharp Large-`n` Asymptotics)

As `n -> inf`,

```
K_G(inf -> n) >= 1 + 1 / n - O(n^{-3/2} * sqrt(ln n)),
```

sharpening Eriksson's (December 2026) `O(n^{-7/6})` remainder bound while matching the optimal leading coefficient `1` of the upper bound `K_G(inf -> n) <= 1 + 1/n + O(n^{-2})`.

**Proof (4 lines).**
Let `R = ||Z||_2` for `Z ~ N(0, I_n)`, with `mu_n = E[R] = sqrt(2) * Gamma((n+1)/2) / Gamma(n/2)` satisfying `mu_n^2 / n = 1 - 1/(2n) + O(n^{-2})`, and set `rho_tilde = mu_n - t` with `t = 2 sqrt(ln n)` (for `n >= 4`).
Since `Z -> ||Z||_2` is 1-Lipschitz, Gaussian concentration yields `P(R < rho_tilde) <= exp(-t^2 / 2) = n^{-2}`; hence `1 - gamma = E[(1 - h^2) 1_{R < rho_tilde}] <= n^{-2}`, `beta_tilde <= mu_n`, and `beta_tilde >= mu_n - rho_tilde * P(R < rho_tilde) = mu_n - O(n^{-3/2})`.
Therefore `lambda = rho_tilde * beta_tilde / (2 n) = 1/2 - t / (2 sqrt(n)) + O(1/n) < 1/2`, so `1 - lambda = 1/2 + t / (2 sqrt(n)) + O(1/n)` and the denominator satisfies `N = beta_tilde^2 / n + lambda (1 - 2 gamma) <= (1 - 1/(2n) + O(n^{-2})) - lambda (1 - 2 n^{-2}) = (1 - lambda) - 1/(2n) + O(n^{-2})`.
Theorem 1 thus gives `K_G(inf -> n) >= (1 - lambda) / ((1 - lambda) - 1/(2n) + O(n^{-2})) = 1 + 1 / (2 n (1 - lambda)) + O(n^{-2}) = 1 + 1/n - O(n^{-3/2} sqrt(ln n))`. QED.

---

## 4. Headline Certified Bounds and Comparison with December 2026 Records

All certified claims in `data/certificate.json` are strictly verified using two independent verifiers:
- `verification/verify_dual.py`: 65-digit outward-rounded `mpmath.iv` interval-arithmetic dual verification across all **137 / 137** pairs, evaluating all incomplete Beta and lower incomplete Gamma integrals via strictly positive-term series with rigorous geometric tail enclosures and verifying concavity stationarity `G'(a1) >= 0 >= G'(a2)`.
- `verification/verify_exact.py`: pure Python standard-library `fractions.Fraction` verification (zero floats, zero `pi`) across all **49 / 49** even-dimension pairs (`d <= 100`), plus the exact rational showcase `K_G(4 -> 2) >= 12125289 / 10520000` at `rho = 4/11`.

The composition baseline `K_G(d -> n) >= K_G(d) / K_G(n)` incorporates the 23 December 2026 real Grothendieck lower bound `K_G^R >= 1.773437` (`teorth/optimizationproblems` PRs `#1481/#1531`), shifting `inf -> 3` from `1.227054` to `1.227177` and `inf -> 4` from `1.167396` to `1.167514`. All **135 / 137** rigorous wins stand.

| Constant | Certified Lower Bound | Closed Form | Best Prior Rigorous Baseline | Margin vs Rigorous | Prior Uncertified Numerics |
|---|---|---|---|---|---|
| `K_G(3 -> 2)` | **1.09804** | 1.09814032 | 1.093360 (Hughes, Lean 4, Dec 2026) | `+0.00468` | 1.1028 (DVP 2025) |
| `K_G(4 -> 2)` | **1.15249** | 1.15259403 | 1.125000 (BBT 2011) | `+0.02749` | 1.1741 (DVP 2025) |
| `K_G(5 -> 2)` | **1.18695** | 1.18705345 | 1.152810 (BBT 2011) | `+0.03414` | 1.1540 (DVP 2025) |
| `K_G(6 -> 2)` | **1.21067** | 1.21077364 | 1.171875 (BBT 2011) | `+0.03880` | 1.1846 (DVP 2025) |
| `K_G(7 -> 2)` | **1.22798** | 1.22808046 | 1.185747 (BBT 2011) | `+0.04223` | 1.2139 (DVP 2025) |
| `K_G(8 -> 2)` | **1.24115** | 1.24125787 | 1.196289 (BBT 2011) | `+0.04486` | 1.2251 (DVP 2025) |
| `K_G(4 -> 3)` | **1.05307** | 1.05317332 | 1.042010 (composition) | `+0.01106` | |
| `K_G(inf -> 3)` | **1.23246** | 1.23256797 | 1.227177 (composition); 1.18104 (Eriksson) | `+0.00528` | |
| `K_G(inf -> 4)` (`K_G^H`) | **1.17839** | 1.17849123 | 1.167514 (composition); 1.13420 (Eriksson) | `+0.01088` | |
| `K_G(inf -> 8)` | **1.09424** | 1.09434595 | 1.072022 (composition); 1.06548 (Eriksson) | `+0.02222` | |
| `K_G(inf -> 16)` | **1.04960** | 1.04970586 | 1.032030 (Eriksson Dec 2026) | `+0.01757` | |
| `K_G(inf -> 32)` | **1.02593** | 1.02603245 | 1.015770 (Eriksson Dec 2026) | `+0.01016` | |

Full 137-row comparison data are provided in `data/comparison.csv`.

---

## 5. Explicit `1152 x 1152` Finite-Matrix Witness for `K_G(3 -> 2)`

In addition to the continuous kernel limit `K_G(3 -> 2) >= 1.09804`, Step 6 of the proof directly produces explicit finite matrices whose `n`-dimensional value is rigorously bounded above by `N(d, n, rho)` without any discretization error on the denominator.

Partition `S^2` into `m = 24 x 48 = 1152` equal-area spherical rectangles `C_{a,b}` defined by `z in [-1 + 2a/24, -1 + 2(a+1)/24]` (`0 <= a < 24`) and `phi in [2 pi b / 48, 2 pi (b+1) / 48]` (`0 <= b < 48`), each of normalized measure `mu = 1 / 1152`, with exact analytical cell centroids `bar_x_i = (1/mu) int_{C_i} x dsigma(x)`. Setting `rho = 41/100` in the kernel `K(x, y) = 3 <x, y> - lambda delta(x, y)` defines the explicit `1152 x 1152` symmetric matrix

```
M_{ij} = 3 * mu^2 * <bar_x_i, bar_x_j> - lambda * mu * delta_{ij}.
```

The standalone 65-digit interval verifier `verification/verify_finite_k32.py` certifies:

- `omega_3(M) >= 0.7576872090` (using unit vectors `u_i = v_i = bar_x_i / ||bar_x_i|| in S^2`),
- `omega_2(M) <= N_dual <= 0.6923755955` (exact embedding into `<f, K g>`),
- **Exact real `1152 x 1152` matrix:** `K_G(3 -> 2) >= omega_3(M) / omega_2(M) >= 1.0943297452 >= 1.094329`,
- **Explicit rational `1152 x 1152` matrix** (rounding every `M_{ij}` to denominator `10^{12}`, total perturbation `<= m^2 / (2 * 10^{12}) = 6.63552 * 10^{-7}` on numerator and denominator): `K_G(3 -> 2) >= 1.0943277381 >= 1.094320`, exceeding Hughes's 11 December 2026 Lean 4 finite-matrix bound `1.09336` by `+0.000968`.

---

## 6. References and Acknowledgments

- J. Briet, H. Buhrman, and B. Toner, *A generalized Grothendieck inequality and nonlocal correlations that require high entanglement*, Commun. Math. Phys. 305 (2011), 827-843 (`arXiv:0901.2009`).
- J. Briet, *Grothendieck Inequalities, Nonlocal Games and Optimization*, PhD Thesis, University of Amsterdam / CWI (2011), Section 3.6, p. 53.
- A. M. Davie, *Lower bound for K_G*, unpublished note (1984).
- J. A. Reeds, *A new lower bound on the real Grothendieck constant*, unpublished manuscript (1991).
- S. Friedland, L.-H. Lim, and M. Lai, *Grothendieck constant is norm of Strassen matrix multiplication tensor* / quaternionic Grothendieck upper bound (`arXiv:2212.00208`).
- S. Designolle, T. Vertesi, and S. Pokutta, *Better bounds on Grothendieck constants of small orders*, Phys. Rev. A (2025) (`arXiv:2409.03739`, Tables III and IV).
- E. Bene and T. Vertesi, *New lower bounds on Grothendieck constants of finite dimension* (September 2026, `arXiv:2609.35399`).
- L. Eriksson, *Exact-Q lower bounds on generalized and quaternionic Grothendieck constants* (10 December 2026, `github.com/lluiseriksson/grothendieck-quaternionic-all-m`).
- Hughes, *Icosahedral Bloch-planar Grothendieck bound* (11 December 2026, `github.com/mathdiscoveries/icosahedral-bloch-planar-grothendieck-bound`).
- Real Grothendieck constant `K_G^R >= 1.773437` (23 December 2026, `teorth/optimizationproblems` PRs `#1481` and `#1531`).
