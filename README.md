# `zeta-proportion-foundry`

[![Verify All 10 Campaigns](https://github.com/MacxMan/zeta-proportion-foundry/actions/workflows/verify.yml/badge.svg)](https://github.com/MacxMan/zeta-proportion-foundry/actions/workflows/verify.yml)
![Node.js >= 18](https://img.shields.io/badge/node-%3E%3D18-brightgreen)
![Zero Dependencies](https://img.shields.io/badge/dependencies-0-blue)
![License: MIT](https://img.shields.io/badge/license-MIT-green)

**The Critical-Line Zero Proportion, Hilbert-Space Pair & $n=3$ Triple-Correlation, Katz–Sarnak Family Density, Dedekind ERH, Non-Abelian Artin $L$-Function, & Zero-Density Foundry**

A self-contained, **zero-dependency** Node.js (`>= 18`) computational verification suite certifying ten exact analytic number theory theorems and ten structural outer-wall obstructions under a frozen statistical referee protocol (`REFEREE_HASH = 056deb3444e64dc9`). Runs end-to-end in **~11 seconds** with zero external npm packages.

---

## Quick Start

```bash
npm test
# or separately:
node --test src/core/przzMultipieceEngine.test.mjs src/core/bcyHigherDegreeEngine.test.mjs src/core/pairCorrelationHilbertEngine.test.mjs src/core/tripleCorrelationSimplexEngine.test.mjs src/core/katzSarnakDensityEngine.test.mjs
node scripts/run_all.mjs
```

Individual campaigns can also be executed directly:

```bash
node src/campaign1_levinson_conrey_variational.mjs
node src/campaign2_przz_multipiece_mollifier.mjs
node src/campaign3_dedekind_erh_class_number.mjs
node src/campaign4_nonabelian_artin_s3_langlands.mjs
node src/campaign5_zero_density_and_prime_gap_cascade.mjs
node src/campaign6_przz_kpiece_optimization.mjs
node src/campaign7_bcy_higher_degree_mollifier.mjs
node src/campaign8_pair_correlation_hilbert_bounds.mjs
node src/campaign9_triple_correlation_simplex_wall.mjs
node src/campaign10_katz_sarnak_family_density_wall.mjs
```

---

## Ten-Campaign Verification Matrix (`REFEREE_HASH = 056deb3444e64dc9`)

| # | Campaign | Exact Law Certified | Residual / Match | Referee AUC (vs. Baseline) | Explicit Outer Wall |
| :- | :--- | :--- | :--- | :--- | :--- |
| **C1** | **Levinson–Conrey Variational Mollifier** | Exact Euler–Lagrange $P^*(u) = \sinh(\alpha u)/\sinh(\alpha)$, $I_{AB}/\theta = -\frac{1}{2}$, Levinson `0.348567 > 1/3`, Conrey `0.407914 > 2/5` | `4.19e-14` (`4.44e-16` on $I_{AB}$) | **`1.0000`** vs. `0.5000` ($p=0.0007$) | Kloosterman $\theta=4/7$ + Cauchy–Schwarz $\theta\to\infty$ saturation (`0.6486`) |
| **C2** | **Hilbert Convergence & Conrey $Q$-Lift** | Hilbert-matrix $P_d^* \to P^*$ ($d=1\dots 6$) & symmetric $Q$-lift crossing `2/5` (`0.39897 -> 0.40791`) at fixed $\theta=4/7$ | `4.19e-14` | **`1.0000`** vs. `0.5000` ($p=0.0007$) | Double diminishing-returns ceiling (`9.13` orders $P$-collapse; `< 2e-4` $Q$-tail) |
| **C3** | **Dedekind ERH & Class Number Formula** | ACNF for 8 quadratic fields, `760/760` Euler factors, `122` negative fundamental $h(D)$ integer checks, GUE $\to$ 2-GUE zero superposition | `4.44e-16` (`3.55e-15` on $h(D)$) | **`0.9997`** vs. `0.5000` ($p=0.0007$) | Siegel–Brauer ineffective lower bound (Heegner terminal $D=-163$) |
| **C4** | **Non-Abelian $S_3$ Artin Reciprocity** | Langlands–Artin $\operatorname{Tr}(\rho_2(\operatorname{Frob}_p)) \equiv c_p(f_{27})$, Hecke $p^2$, Euler cubic reciprocity, Chebotarev ($5{,}131$ primes) | **`667/667`**, `330/330`, `0` ($A_5$ Brauer) | **`1.0000`** vs. `0.5000` ($p=0.0007$) | $A_5$ icosahedral Brauer virtual-character pole obstruction (weight `-2`) |
| **C5** | **Zero-Density & Prime-Gap Cascade** | Ingham $\to$ Huxley (`12/5 -> 7/12`) $\to$ **Guth–Maynard 2024** (`30/13 -> 17/30`), prime sieve to $1.2\times 10^6$ (`92,938` primes) | `0` ($\sigma = 0.7$ crossover) | **`1.0000`** vs. `0.5000` ($p=0.0007$) | Density-Hypothesis $\theta = 1/2$ ceiling (`582,135x` gap to Cramér at $10^{18}$) |
| **C6** | **PRZZ $K$-Piece Variational Push** | Exact Feng `0.4128`, PRZZ `0.417293962` (`2.88e-11`) & $\kappa^* = 0.407511457$ (`7.20e-11`); $K=4$ push $\kappa = 0.4172958778$, $\kappa^* = 0.4075192687$, $\theta=1 \to 0.610735$ | `5.10e-16` (stat.), `1.33e-15` (quad.) | **`1.0000`** vs. `0.5000` ($p=0.0007$) | $d=1$ super-exponential saturation (`7.38`-decade collapse) & `564.2x` Hessian blowup |
| **C7** | **Higher-Degree ($d=2, \mu_2$) BCY Mollifier** | Exact 2D bivariate Taylor-jet reproduction of BCY (2011) $\kappa = 0.41051214$ & $\kappa^* = 0.40580291$; $\Delta\kappa_{d=2} \propto \theta_2^{4.588}$ (`R² = 0.99986`), $\theta_2: \frac{1}{2}\to\frac{4}{7}$ lifts gain `1.80x`, $\theta_1=\theta_2=1 \to 0.54245$ | `9.03e-11` (quad.), `2.41e-14` (stat.) | **`1.0000`** vs. `0.5000` ($p=0.0007$) | $d=2$ degree saturation (`99.5%` from $x^3$, `5.63`-dec. collapse) & `1.05e+7` Hessian wall + $\theta_2 < 1/2$ barrier |
| **C8** | **Hilbert-Space Pair-Correlation Bounds** | Exact Fredholm extremizer $p_1(A) = 2 - \frac{A}{2} - \frac{1}{\sqrt{2}}\cot(\frac{A}{\sqrt{2}})$ (`67.250%` at $A=1$, beating Fejér `2/3` & PRZZ `+25.5%`); GUE $A=2 \to 93.23\%$, $A=4 \to 98.87\%$; empirical check on `114` zeta zeros + BGSTB leakage | **`1.55e-15`** (Fredholm), **`0`** (AH at $A=1$) | **`1.0000`** ($A=2$) vs. `0.5000` ($A=1$, $p=0.0007$) | $A=1$ Fourier-support blindness (`0` diff vs. AH lattice; `32.75%` dual double-zero measure on roots of $f_1^*$) |
| **C9** | **Rudnick–Sarnak $n=3$ Triple Correlation** | Exact hexagonal GUE cumulant $\widehat{T}_3^{\text{GUE}} = 2(1 - \max(|\alpha_1|,|\alpha_2|,|\alpha_1+\alpha_2|))_+$; $D_6$ variational $J_3(1)=2.1663$ (`-3.28` below Poisson `5.446`, $p_1+p_2 \ge 85.42\% \to 97.34\%$ at $A=2 \to 99.05\%$ at $A=3$); `114` zeta zeros `1.912` | **`3.82e-14`** (`49/9`), **`1.78e-15`** (stat.), **`0`** (AH at $A=1$) | **`1.0000`** ($A=2$) vs. `0.5000` ($A=1$, $p=0.0007$) | 2D hexagonal AH indistinguishability (`0` diff on $\mathcal{H}_1$, 6 Bragg satellites outside; no finite $n$ inside $\sum|\alpha_j|<2$ breaks AH) |
| **C10** | **Katz–Sarnak 1-Level Family Density** | Exact 5-group Parseval; Hilbert variational non-vanishing: $U$ `50.0%`, $USp$ `75.0% -> 94.27%` ($\sigma=1\to 2$), $SO_{\text{even}}$ `25.0% -> 56.77%`; real quadratic $USp$ (`1,823` $d$, Miller err `0.0058`) vs. prime $U$ (`597` $\chi \bmod 599$, err `0.0063`) | **`4.44e-16`** (stat.), **`1.11e-16`** ($1/\sigma$), **`0`** ($O$ vs. $SO_e$) | **`1.0000`** ($USp$ vs. $U$, $p=0.0007$; base `0.5000`) | $O$ vs. $SO_{\text{even}}$ blind at $\sigma\le 1$ (`AUC=0.50 -> 1.00` at $\sigma=2$); uncancelled $L^1$ explodes `13.3×` (`345.8×` family cancellation lost at $M=1$) |

---

## Repository Structure

```text
zeta-proportion-foundry/
├── .github/workflows/verify.yml                          # Automated CI verification on Node 18/20/22
├── docs/
│   ├── THEOREMS_AND_PROOFS.md                            # Full proofs, exact residuals & outer-wall analyses
│   └── zeta_proportion_artin_obstructions.tex            # Compile-ready arXiv LaTeX preprint
├── receipts/
│   └── latest_verification.json                          # Machine-readable frozen-referee output receipt
├── scripts/
│   └── run_all.mjs                                       # Unified 10-campaign runner & receipt writer
├── src/
│   ├── core/
│   │   ├── levinsonConreyEngine.mjs                      # 24-pt Gauss-Legendre, exact EL & Hilbert solver
│   │   ├── przzMultipieceEngine.mjs                      # Arbitrary-K PRZZ/Feng exact bilinear solver & Jacobi spectrum
│   │   ├── przzMultipieceEngine.test.mjs                 # node:test unit suite for PRZZ K-piece engine
│   │   ├── bcyHigherDegreeEngine.mjs                     # Exact 2D bivariate Taylor-jet d=2 (mu_2) BCY solver
│   │   ├── bcyHigherDegreeEngine.test.mjs                # node:test unit suite for d=2 BCY engine
│   │   ├── pairCorrelationHilbertEngine.mjs              # Exact Fredholm-Galerkin Hilbert pair-correlation engine
│   │   ├── pairCorrelationHilbertEngine.test.mjs         # node:test unit suite for Hilbert pair-correlation engine
│   │   ├── tripleCorrelationSimplexEngine.mjs            # Exact Rudnick-Sarnak n=3 hexagonal cumulant & D_6 solver
│   │   ├── tripleCorrelationSimplexEngine.test.mjs       # node:test unit suite for Rudnick-Sarnak n=3 engine
│   │   ├── katzSarnakDensityEngine.mjs                   # Exact Katz-Sarnak 1-level density, non-vanishing & Dirichlet family engine
│   │   ├── katzSarnakDensityEngine.test.mjs              # node:test unit suite for Katz-Sarnak 1-level density engine
│   │   ├── dedekindAndArtin.mjs                          # Kronecker, exact L(1,chi_D), S_3 Frobenius & f_27
│   │   └── refereeAndZeta.mjs                            # Adaptive Euler-Maclaurin Hurwitz zeta & referee
│   ├── campaign1_levinson_conrey_variational.mjs
│   ├── campaign2_przz_multipiece_mollifier.mjs
│   ├── campaign3_dedekind_erh_class_number.mjs
│   ├── campaign4_nonabelian_artin_s3_langlands.mjs
│   ├── campaign5_zero_density_and_prime_gap_cascade.mjs
│   ├── campaign6_przz_kpiece_optimization.mjs
│   ├── campaign7_bcy_higher_degree_mollifier.mjs
│   ├── campaign8_pair_correlation_hilbert_bounds.mjs
│   ├── campaign9_triple_correlation_simplex_wall.mjs
│   └── campaign10_katz_sarnak_family_density_wall.mjs
├── CITATION.cff
├── LICENSE
└── package.json
```

---

## Scientific Scope & Honesty Statement

This repository **does not** claim proofs of the Riemann Hypothesis, Extended Riemann Hypothesis, Density Hypothesis, or general Artin Holomorphicity Conjecture. Instead, it provides deterministic, machine-verifiable implementations of exact unconditional theorems (Levinson–Conrey variational bounds, Analytic Class Number Formula, Hecke's weight-1 $S_3$ Langlands reciprocity, Euler cubic reciprocity, Chebotarev density, and Guth–Maynard 2024 zero-density cascades) paired with explicit quantitative outer walls certifying where each method halts.

---

## Citation & License

Licensed under the [MIT License](LICENSE). See [`CITATION.cff`](CITATION.cff) for BibTeX / software citation metadata.
