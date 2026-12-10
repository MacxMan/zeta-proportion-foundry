# `zeta-proportion-foundry`

[![Verify All 5 Campaigns](https://github.com/MacxMan/zeta-proportion-foundry/actions/workflows/verify.yml/badge.svg)](https://github.com/MacxMan/zeta-proportion-foundry/actions/workflows/verify.yml)
![Node.js >= 18](https://img.shields.io/badge/node-%3E%3D18-brightgreen)
![Zero Dependencies](https://img.shields.io/badge/dependencies-0-blue)
![License: MIT](https://img.shields.io/badge/license-MIT-green)

**The Critical-Line Zero Proportion, Dedekind ERH, Non-Abelian Artin $L$-Function, & Zero-Density Prime-Gap Foundry**

A self-contained, **zero-dependency** Node.js (`>= 18`) computational verification suite certifying five exact analytic number theory theorems and five structural outer-wall obstructions under a frozen statistical referee protocol (`REFEREE_HASH = 056deb3444e64dc9`). Runs end-to-end in **~1.3 seconds** with zero external npm packages.

---

## Quick Start

```bash
node scripts/run_all.mjs
```

Individual campaigns can also be executed directly:

```bash
node src/campaign1_levinson_conrey_variational.mjs
node src/campaign2_przz_multipiece_mollifier.mjs
node src/campaign3_dedekind_erh_class_number.mjs
node src/campaign4_nonabelian_artin_s3_langlands.mjs
node src/campaign5_zero_density_and_prime_gap_cascade.mjs
```

---

## Five-Campaign Verification Matrix (`REFEREE_HASH = 056deb3444e64dc9`)

| # | Campaign | Exact Law Certified | Residual / Match | Referee AUC (vs. Baseline) | Explicit Outer Wall |
| :- | :--- | :--- | :--- | :--- | :--- |
| **C1** | **Levinson–Conrey Variational Mollifier** | Exact Euler–Lagrange $P^*(u) = \sinh(\alpha u)/\sinh(\alpha)$, $I_{AB}/\theta = -\frac{1}{2}$, Levinson `0.348567 > 1/3`, Conrey `0.407914 > 2/5` | `4.19e-14` (`4.44e-16` on $I_{AB}$) | **`1.0000`** vs. `0.5000` ($p=0.0007$) | Kloosterman $\theta=4/7$ + Cauchy–Schwarz $\theta\to\infty$ saturation (`0.6486`) |
| **C2** | **Hilbert Convergence & Conrey $Q$-Lift** | Hilbert-matrix $P_d^* \to P^*$ ($d=1\dots 6$) & symmetric $Q$-lift crossing `2/5` (`0.39897 -> 0.40791`) at fixed $\theta=4/7$ | `4.19e-14` | **`1.0000`** vs. `0.5000` ($p=0.0007$) | Double diminishing-returns ceiling (`9.13` orders $P$-collapse; `< 2e-4` $Q$-tail) |
| **C3** | **Dedekind ERH & Class Number Formula** | ACNF for 8 quadratic fields, `760/760` Euler factors, `122` negative fundamental $h(D)$ integer checks, GUE $\to$ 2-GUE zero superposition | `4.44e-16` (`3.55e-15` on $h(D)$) | **`0.9997`** vs. `0.5000` ($p=0.0007$) | Siegel–Brauer ineffective lower bound (Heegner terminal $D=-163$) |
| **C4** | **Non-Abelian $S_3$ Artin Reciprocity** | Langlands–Artin $\operatorname{Tr}(\rho_2(\operatorname{Frob}_p)) \equiv c_p(f_{27})$, Hecke $p^2$, Euler cubic reciprocity, Chebotarev ($5{,}131$ primes) | **`667/667`**, `330/330`, `0` ($A_5$ Brauer) | **`1.0000`** vs. `0.5000` ($p=0.0007$) | $A_5$ icosahedral Brauer virtual-character pole obstruction (weight `-2`) |
| **C5** | **Zero-Density & Prime-Gap Cascade** | Ingham $\to$ Huxley (`12/5 -> 7/12`) $\to$ **Guth–Maynard 2024** (`30/13 -> 17/30`), prime sieve to $1.2\times 10^6$ (`92,938` primes) | `0` ($\sigma = 0.7$ crossover) | **`1.0000`** vs. `0.5000` ($p=0.0007$) | Density-Hypothesis $\theta = 1/2$ ceiling (`582,135x` gap to Cramér at $10^{18}$) |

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
│   └── run_all.mjs                                       # Unified 5-campaign runner & receipt writer
├── src/
│   ├── core/
│   │   ├── levinsonConreyEngine.mjs                      # 24-pt Gauss-Legendre, exact EL & Hilbert solver
│   │   ├── dedekindAndArtin.mjs                          # Kronecker, exact L(1,chi_D), S_3 Frobenius & f_27
│   │   └── refereeAndZeta.mjs                            # Adaptive Euler-Maclaurin Hurwitz zeta & referee
│   ├── campaign1_levinson_conrey_variational.mjs
│   ├── campaign2_przz_multipiece_mollifier.mjs
│   ├── campaign3_dedekind_erh_class_number.mjs
│   ├── campaign4_nonabelian_artin_s3_langlands.mjs
│   └── campaign5_zero_density_and_prime_gap_cascade.mjs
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
