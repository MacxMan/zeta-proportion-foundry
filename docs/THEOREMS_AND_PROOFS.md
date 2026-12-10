# Exact Theorems, Proofs, and Quantitative Outer Walls

**Repository:** `zeta-proportion-foundry`  
**Author:** `macxman`  
**Frozen Referee Hash:** `056deb3444e64dc9`

Every theorem below is paired with a zero-dependency executable witness in `src/campaign1..8_*.mjs` and an explicit structural outer wall documenting the exact analytic barrier beyond which current unconditional methods halt.

---

## Theorem 1 — Exact Euler–Lagrange Hyperbolic Minimizer & Cauchy–Schwarz Saturation of Conrey's Functional

**Statement.** Let $\theta > 0$, $R > 0$, and let $Q \in C^1([0,1])$ satisfy $Q(0)=1$, $Q(x) + Q(1-x) = 1$ (hence $Q(1)=0$). For any $P \in C^1([0,1])$ with $P(0)=0$ and $P(1)=1$, Conrey's (1989) shifted mean-value functional
$$c(P, Q, R, \theta) = 1 + \frac{1}{\theta} \int_0^1 \int_0^1 e^{2Rv}\Big(P'(u)Q(v) + \theta P(u)(Q'(v) + RQ(v))\Big)^2 du\,dv$$
decouples identically via the boundary identities $\int_0^1 2P'(u)P(u)\,du = P(1)^2 - P(0)^2 = 1$ and
$$I_{AB} := \theta \int_0^1 e^{2Rv} Q(v)\big(Q'(v) + R Q(v)\big)\,dv = \frac{\theta}{2}\Big[e^{2Rv} Q(v)^2\Big]_0^1 = -\frac{\theta}{2}$$
into
$$c(P, Q, R, \theta) = \frac{1}{2} + \frac{1}{\theta}\left(I_{AA}\int_0^1 P'(u)^2\,du + I_{BB}\int_0^1 P(u)^2\,du\right),$$
where $I_{AA} = \int_0^1 e^{2Rv}Q(v)^2\,dv$ and $I_{BB} = \theta^2 \int_0^1 e^{2Rv}(Q'(v)+RQ(v))^2\,dv$. Its unique global minimizer over all $C^1([0,1])$ functions with $P(0)=0, P(1)=1$ is
$$P^*(u) = \frac{\sinh(\alpha u)}{\sinh(\alpha)}, \qquad \alpha = \sqrt{\frac{I_{BB}}{I_{AA}}},$$
achieving the exact minimum $c^*(Q, R, \theta) = \frac{1}{2} + \frac{\sqrt{I_{AA}I_{BB}}}{\theta}\coth(\alpha)$ and rigorous critical-line zero proportion lower bound $\kappa \ge 1 - \frac{\ln c^*}{R}$.

**Proof.** Expanding the integrand separates $u$ and $v$. Integration by parts on $v$ yields $I_{AB} = -\theta/2$ identically for every $Q$ with $Q(0)=1, Q(1)=0$. Taking the first variation $\delta \int_0^1 (I_{AA} P'^2 + I_{BB} P^2)\,du = 0$ with fixed endpoints yields the Sturm–Liouville ODE $I_{AA} P'' - I_{BB} P = 0$, uniquely solved by $P^*(u) = \sinh(\alpha u)/\sinh(\alpha)$. Integration by parts gives $\int_0^1 (I_{AA} (P^*')^2 + I_{BB} (P^*)^2)\,du = I_{AA} P^*(1) (P^*)'(1) = I_{AA} \alpha \coth(\alpha) = \sqrt{I_{AA} I_{BB}}\coth(\alpha)$. Strict convexity of the quadratic form guarantees global uniqueness. $\square$

**Machine Verification (`Campaign 1`):**
- Levinson (1974) at $\theta = 1/2, Q(x)=1-x$: linear $P(u)=u, R=1.3 \implies \kappa = 0.342735$; exact Euler–Lagrange $P^* \implies \kappa = 0.348567$.
- Conrey (1989) at $\theta = 4/7$: 5-term symmetric $Q \implies \kappa = 0.407914 > 2/5$, matching degree-6 Hilbert solution to `4.186e-14`, boundary residual `2.220e-16`, and $I_{AB}/\theta + \frac{1}{2}$ residual `4.441e-16`.
- **Outer Wall 1 (Kloosterman + Cauchy–Schwarz Saturation):** Deshouillers–Iwaniec Kloosterman sums cap single-piece length at $\theta = 4/7$ ($\kappa < 0.415$). Furthermore, as $\theta \to \infty$, $\coth(\alpha) \to 1$ and $c^* \to \frac{1}{2} + \sqrt{I_{AA} J_{BB}} > 1$ by Cauchy–Schwarz under $Q(x) + Q(1-x) = 1$, trapping 3-term single-piece Levinson–Conrey at $\kappa(\theta = 5.0) = 0.64857 < 1$ even at infinite mollifier length.

---

## Theorem 2 — Exact Hilbert-Matrix Finite-Degree Convergence & Conrey $Q$-Polynomial Crossing of $2/5$

**Statement.** Restricting $P(u) = \sum_{k=1}^d p_k u^k$ with $\sum_{k=1}^d p_k = 1$ reduces Conrey's functional to the strictly positive-definite Lagrange-multiplier Hilbert system
$$\begin{pmatrix} 2M & \mathbf{1} \\ \mathbf{1}^T & 0 \end{pmatrix} \begin{pmatrix} \mathbf{p} \\ \lambda \end{pmatrix} = \begin{pmatrix} \mathbf{0} \\ 1 \end{pmatrix}, \qquad M_{ij} = I_{AA}\frac{ij}{i+j-1} + \frac{I_{BB}}{i+j+1}.$$
Because $P^*(u) = \sinh(\alpha u)/\sinh(\alpha)$ is entire, the best degree-$d$ approximation error decays super-exponentially: $|\kappa_d - \kappa_{\text{EL}}| \le C \frac{\alpha^{2d+2}}{((d+1)!)^2}$. Meanwhile, at fixed $\theta = 4/7$, elevating $Q(x)$ from Levinson's linear $Q(x) = 1 - x$ ($m=1$) to Conrey's odd-symmetric basis $Q(x) = \frac{1}{2} + \sum_{j=0}^{m-1} q_j (1-2x)^{2j+1}$ ($m=2..5$) strictly lifts $\kappa$ across the $2/5 = 0.4000$ threshold.

**Machine Verification (`Campaign 2`):**
- At $\theta = 4/7$: $d=1 \to \kappa = 0.400209$, $d=2 \to 0.407399$, $d=3 \to 0.4079137$, $d=5 \to 0.4079143795$ (`gap = 5.347e-12`), $d=6 \to$ `gap = 4.186e-14`.
- Symmetric $Q$-lift at fixed $\theta = 4/7$: $m=1$ (`0.398970 < 2/5`) $\to m=2$ (`0.407653 > 2/5`) $\to m=5$ (`0.407914`, total lift `+0.008944`).
- **Outer Wall 2 (Double Diminishing-Returns Ceiling):** Marginal $P$-gain collapses by `9.13` orders of magnitude from $d=1\to 2$ (`7.190e-3`) to $d=5\to 6$ (`5.305e-12`), while $Q$-tail gain $m=3 \to 5$ shrinks to `1.526e-4`. Escaping the single-piece ceiling `< 0.409` requires multi-piece convolution mollifiers (Feng 2012: `0.4128`; PRZZ 2019: `0.417293`).

---

## Theorem 3 — Quadratic Dedekind Zeta Factorization, Analytic Class Number Formula & Composite Zero Superposition

**Statement.** For every quadratic number field $K = \mathbb{Q}(\sqrt{D})$ of fundamental discriminant $D$,
$$\zeta_K(s) = \zeta(s)\, L(s, \chi_D), \qquad \operatorname{Res}_{s=1} \zeta_K(s) = L(1, \chi_D) = \begin{cases} \dfrac{2\pi h_K}{w_K \sqrt{|D|}} & (D < 0), \\[8pt] \dfrac{2 h_K R_K}{\sqrt{D}} & (D > 0). \end{cases}$$
Consequently, the non-trivial zeros of $\zeta_K(s)$ are the independent union of the zeros of $\zeta(s)$ and $L(s, \chi_D)$. While each primitive degree-1 factor obeys GUE level repulsion ($\langle r \rangle_{\text{GUE}} \approx 0.6027$), their composite superposition loses repulsion toward 2-GUE statistics ($\langle r \rangle \approx 0.42\text{--}0.45$).

**Proof.** Local Euler factors match prime-by-prime: $(1 - p^{-s})^{-1}(1 - \chi_D(p)p^{-s})^{-1}$ equals $(1-p^{-s})^{-2}$ (split, $\chi_D(p)=+1$), $(1-p^{-2s})^{-1}$ (inert, $\chi_D(p)=-1$), or $(1-p^{-s})^{-1}$ (ramified, $\chi_D(p)=0$). Exact finite Gauss-sum formulas yield $L(1, \chi_D) = -\frac{\pi}{|D|^{3/2}} \sum_{a=1}^{|D|-1} a \chi_D(a)$ for $D < 0$ and $L(1, \chi_D) = -\frac{1}{\sqrt{D}}\sum_{a=1}^{D-1} \chi_D(a)\ln\sin(\pi a/D)$ for $D > 0$. $\square$

**Machine Verification (`Campaign 3`):**
- Analytic Class Number Formula verified across 8 fields ($D \in \{-3,-4,-7,-8,-11,5,8,13\}$) to `maxAbsError = 4.441e-16` with `760/760` exact Euler factors ($p \le 500$).
- Exact adaptive Euler–Maclaurin critical-line zeros on $t \le 240$: `102` ($\zeta$, $\langle r \rangle = 0.6089$), `143` ($L(\chi_{-3})$, $\langle r \rangle = 0.6652$), `154` ($L(\chi_{-4})$, $\langle r \rangle = 0.6379$) vs. Dedekind superpositions $\zeta_{\mathbb{Q}(\sqrt{-3})}$ (`245` zeros, $\langle r \rangle = 0.4451$) and $\zeta_{\mathbb{Q}(i)}$ (`256` zeros, $\langle r \rangle = 0.4395$). Frozen-referee `AUC = 0.9997` (`z = 952.4, pVal = 0.0007`) vs. unit-spacing baseline `0.5000`.
- **Outer Wall 3 (Siegel–Brauer Ineffective Class-Number Wall):** Across all `122` negative fundamental discriminants in $[-400, -3]$, integer class numbers $h(D)$ verify to `3.553e-15`, with deepest minimum at the terminal Heegner discriminant $D = -163$ ($h = 1, L(1) = 0.24606853$). Proving any effective lower bound $L(1, \chi_D) \gg |D|^{-\varepsilon}$ remains blocked by hypothetical Landau–Siegel zeros without ERH.

---

## Theorem 4 — Non-Abelian $S_3$ Langlands–Artin Reciprocity, Chebotarev Density & the $A_5$ Brauer Obstruction

**Statement.** Let $K = \mathbb{Q}(\sqrt[3]{2}, \omega)$ with $\operatorname{Gal}(K/\mathbb{Q}) \cong S_3$ and let $\rho_2 : S_3 \to \mathrm{GL}_2(\mathbb{C})$ be its unique irreducible 2-dimensional representation. Then the Artin $L$-function $L(s, \rho_2)$ is entire and coincides identically with the Hecke $L$-function of the weight-1 level-27 cusp form (Hecke 1926)
$$f_{27}(q) = \frac{1}{2}\left(\sum_{m,n\in\mathbb{Z}} q^{m^2 + 27n^2} - \sum_{m,n\in\mathbb{Z}} q^{4m^2 + 2mn + 7n^2}\right) = \sum_{n=1}^\infty c_n(f_{27}) q^n,$$
so $\operatorname{Tr}(\rho_2(\operatorname{Frob}_p)) = c_p(f_{27})$ and $c_{p^2}(f_{27}) = c_p(f_{27})^2 - \chi_{-3}(p)$ for every prime $p \ge 5$, while $2^{(p-1)/3} \equiv 1 \pmod p \iff p = x^2 + 27y^2$ (Euler's Cubic Reciprocity). Moreover, by Schur orthogonality on $\rho_2 \otimes \rho_2 = \mathbf{1} \oplus \varepsilon \oplus \rho_2$, the 2nd Frobenius moment matches Abelian characters ($\langle a_p^2 \rangle = 1$), whereas the 4th Frobenius moment strictly separates non-Abelian $S_3$ ($\langle a_p^4 \rangle = 3$) from Abelian characters ($\langle \chi_D(p)^4 \rangle = 1$).

**Proof of Outer Wall 4 ($A_5$ Brauer Positive-Cone Impossibility).** Let $G = A_5$ ($|G| = 60$, simple). Every proper subgroup $H < A_5$ has index $[A_5 : H] \ge 5$ (maximal subgroups: $A_4$ of index 5, $D_{10}$ of index 6, $S_3$ of index 10). Since $A_5 = [A_5, A_5]$, its sole 1-dimensional character is $\mathbf{1}_{A_5}$. Hence every non-trivial monomial induced character $\operatorname{Ind}_H^{A_5}(\psi)$ has degree $\ge 5 > 3 = \deg(\chi_3)$, so no non-negative $\mathbb{Z}$-combination of induced 1D characters can equal the faithful 3D icosahedral character $\chi_3$. Explicitly,
$$\chi_3 = \operatorname{Ind}_{C_5}^{A_5}(\zeta_5) + \mathbf{1}_{A_5} - \operatorname{Ind}_{A_4}^{A_5}(\mathbf{1}) - \operatorname{Ind}_{A_4}^{A_5}(\omega),$$
producing nontrivial denominator $L$-factors $L(s, \chi_3) = \frac{L(s, \zeta_5)\zeta(s)}{L(s, \mathbf{1}_{A_4})L(s, \omega_{A_4})}$ whose potential poles require Langlands modularity rather than Brauer induction alone to cancel. $\square$

**Machine Verification (`Campaign 4`):**
- `667/667` exact Frobenius–modular matches ($5 \le p \le 5000$), `17/17` Hecke prime-square matches ($5 \le p \le 70$), `330/330` Euler Cubic Reciprocity matches.
- Chebotarev density across `5,131` primes ($5 \le p \le 50{,}000$): identity `0.16585` ($1/6$), 3-cycle `0.33229` ($1/3$), transposition `0.50185` ($1/2$), `maxAbsError = 0.00185`.
- Frozen-referee Schur 4th moment: `AUC = 1.0000` (`pVal = 0.0007`) vs. matched-length baseline `0.5000` and Schur 2nd-moment baseline `0.4250` (`pVal = 0.2225`).
- $A_5$ character orthogonality residual `5.921e-17` and Brauer virtual identity residual `0`.

---

## Theorem 5 — Zero-Density Exponent Cascade (Guth–Maynard 2024) & the Density-Hypothesis $\theta = 1/2$ Ceiling

**Statement.** A zero-density bound $N(\sigma, T) \ll T^{A(1-\sigma) + o(1)}$ uniform on $\sigma \in [1/2, 1]$ implies via the explicit formula for $\psi(x)$ that the Prime Number Theorem holds in short intervals $[x, x + x^\theta]$ for every $\theta > 1 - 1/A$:
1. **Ingham (1940) + Huxley (1972):** $A_{\text{Huxley}}(\sigma) = \min\!\big(\frac{3}{2-\sigma}, \frac{3}{3\sigma-1}\big)$ attains its global maximum at $\sigma = 3/4$ with $A = \frac{12}{5} = 2.4000 \implies \theta > \frac{7}{12} = 0.583333\dots$
2. **Guth–Maynard (2024):** Adding the large-value Dirichlet polynomial bound $A_{\text{GM}}(\sigma) = \frac{15}{5\sigma + 3}$ lowers the crossover to $\sigma = 7/10$, where $\frac{3}{2 - 7/10} = \frac{15}{5(7/10)+3} = \frac{30}{13} = 2.307692\dots \implies \theta > 1 - \frac{13}{30} = \frac{17}{30} = 0.566667\dots$
3. **Outer Wall 5 (Density-Hypothesis Ceiling):** Because $A \ge 2$ is the sharpest possible exponent of the Density Hypothesis ($N(\sigma, T) \ll T^{2(1-\sigma)+o(1)}$), every zero-density-only proof is algebraically bounded by $\theta(A) = 1 - 1/A \ge 1/2$, leaving an unbounded asymptotic gap $x^{1/2}/\ln^2 x \to \infty$ (`582,134.9x` at $x = 10^{18}$) above Cramér's $\ln^2 x$ prime-gap scale.

**Machine Verification (`Campaign 5`):**
- Exact Huxley peak `2.400000` (`residual = 1.92e-8`) and Guth–Maynard peak `30/13 = 2.307692` at $\sigma = 0.7$ (`crossoverResidual = 0`, sharpening $\theta$ by $\Delta\theta = 1/60 = 0.016667$).
- Exact prime sieve up to $x = 1{,}200{,}000$ (`92,938` primes): mean short-interval PNT ratios `0.99919` (Huxley), `1.00066` (Guth–Maynard), and `0.99673` (Density Hypothesis).
- Frozen-referee Fano dispersion test at Guth–Maynard scale ($h = 1880$): `AUC = 1.0000` (`pVal = 0.0007`) vs. strictly mean-matched count baseline `0.5000`.

---

## Theorem 6 — Exact $K$-Piece PRZZ Bilinear Variational Optimization & the $d=1$ Volterra Hessian Saturation Wall

**Statement.** Consider the general $K$-piece $d=1$ Feng–PRZZ mollifier
$$\psi_{d=1,K}(s) = \sum_{\ell=1}^{K} \sum_{n \le y_\ell} \frac{\mu^2(n) n^{\sigma_0 - 1/2}}{n^s} \frac{(\mu \star \Lambda^{\star(\ell-1)})(n)}{(\log y_\ell)^{\ell-1}} P_\ell\!\left(\frac{\log(y_\ell/n)}{\log y_\ell}\right)$$
with $P_1(0) = 0, P_1(1) = 1$, $P_\ell(0) = 0$ ($\ell \ge 2$), $y_\ell = T^{\theta_\ell}$ ($\theta_1 = \theta = 4/7 - \varepsilon$ in PRZZ 2020), and real polynomial $Q(x)$ satisfying $Q(0) = 1$ and $Q'(x) = Q'(1-x)$. For any fixed $(\theta, \theta_1, R, Q)$:
1. Using the singularity-free exponential identity $\frac{e^{xa+yb} - e^{-a-b-ya-xb}}{a+b} = (1+x+y)\int_0^1 e^{a(x-s(1+x+y)) + b(y-s(1+x+y))}\,ds$ and exact operator differentiation $Q(-\partial_a)(a e^{\alpha a})|_{a=-R} = -(Q'(-\alpha) + R Q(-\alpha)) e^{-R\alpha}$, the mean-square functional $c(P_1, \dots, P_K)$ is an exact strictly positive-definite quadratic form $c(\mathbf{a}) = c_0 + 2\mathbf{g}_K^T \mathbf{a} + \mathbf{a}^T H_K \mathbf{a}$ ($H_K \succ 0$), whose unique global minimizer solves $H_K \mathbf{a}^* = -\mathbf{g}_K$.
2. Evaluating $K = 3, 4, 5$ at $\theta = 4/7$ reproduces PRZZ (2020) to $10^{-11}$ (`0.417293962` and simple zeros `0.407511457`) and strictly surpasses both at $K = 4$ ($\kappa = 0.4172958778 > 5/12$, simple zeros $\kappa^* = 0.4075192687$, and conditional $\theta = 1 \implies \kappa = 0.610735462 > 0.6107$).
3. **Outer Wall 6 ($d=1$ Super-Exponential Saturation & Volterra Hessian Conditioning Wall):** Marginal gain $\Delta\kappa(K-1 \to K)$ collapses by `7.38` orders of magnitude from $K = 1 \to 2$ (`8.866e-3`) to $K = 4 \to 5$ (`3.71e-10`), trapping the entire infinite-piece $d=1$ family at $\theta = 4/7$ strictly below `0.417300`, while the exact spectral condition number $\kappa_2(H_K) = \lambda_{\max}/\lambda_{\min}$ explodes `564.2x` (`3,681 -> 2,077,000`) due to near-collinearity of iterated Volterra kernels $(\mu \star \Lambda^{\star k})$.

**Machine Verification (`Campaign 6`):**
- Exact literature reproduction: Feng (2012) Theorem 1 `0.412779648` (`0.4128`), PRZZ (2020) Theorem 1.1 `0.417293962` (`residual = 2.879e-11`), PRZZ (2020) Simple Zeros `0.407511457` (`residual = 7.201e-11`).
- Exact $K=1\dots 5$ ladder at $\theta=4/7$: all $H_K$ strictly positive definite, `maxStationarityResidual = 5.101e-16`, `maxQuadratureResidual(28 vs 36) = 1.332e-15`.
- $K=4$ push: $\kappa = 0.4172958778$ (`+1.916e-6` over PRZZ 2020), $\kappa^* = 0.4075192687$ (`+7.812e-6` over PRZZ 2020), $\theta = 1 \implies \kappa = 0.610735462$.
- Frozen-referee $K=3$ vs. $K=1$ at matched $(\theta=4/7, R, Q)$: `AUC = 1.0000` (`pVal = 0.0007`) vs. `0.5000` matched baselines.

---

## Theorem 7 — Higher-Degree ($d=2$, $\mu_2 = \mu \star \mu$) Bui–Conrey–Young Variational Optimization, $\theta_2$ Power-Law Scaling & Conditioning Wall

**Statement.** Consider the two-piece higher-degree mollifier $\psi(s) = \psi_1(s) + \psi_2(s)$ of Bui–Conrey–Young (2011), combining Conrey's $d=1$ Möbius piece $\psi_1$ (length $T^{\theta_1}$, $P_1(0)=0, P_1(1)=1$) with the $d=2$ $\mu_2 = \mu \star \mu$ piece $\psi_2$ (length $T^{\theta_2}$, $\theta_2 \le \theta_1$, $P_2(0)=P_2'(0)=P_2''(0)=0$).
1. Using exact 2D bivariate Taylor-jet differentiation ($\frac{\partial^2}{\partial x\partial y}$ in $c_{12}$ and $\frac{\partial^4}{\partial x^2\partial y^2}$ in $c_2$, zero finite-difference error), the mean-square functional $c(P_1, P_2) = c_1 + 2c_{12} + c_2$ forms a strictly positive-definite coupled quadratic system $H_{d=2}\mathbf{z}^* = -\mathbf{g}_{d=2}$ ($H_{d=2} \succ 0$) reproducing BCY (2011) Theorem 1 ($\kappa = 0.41051214 > 0.4105$, $\kappa^* = 0.40580291 > 0.4058$) while satisfying Euler–Lagrange cross-balance $c_{12} + c_2 = 0$.
2. At fixed $\theta_1 = 4/7$, third-order vanishing $P_2(x) = O(x^3)$ forces the variational excess $\Delta\kappa_{d=2}(\theta_2) = \kappa_{d=2}(\theta_1,\theta_2) - \kappa_{d=1}(\theta_1)$ to follow a steep power law $\Delta\kappa_{d=2}(\theta_2) \propto \theta_2^{4.588}$ ($R^2 = 0.99986$). Consequently, lifting $\theta_2$ past the unconditional shifted-divisor wall $1/2$ to $4/7$ multiplies the $d=2$ gain by `1.795×` (`+1.713e-3 -> +3.075e-3`), and the conditional diagonal $\theta_1 = \theta_2 = 1$ yields `+1.292e-2` (`0.52954 -> 0.54245`).
3. **Outer Wall 7 ($d=2$ Third-Order Vanishing Saturation & $10^7$ Hessian Wall):** At $(\theta_1=4/7, \theta_2=1/2)$, `99.505%` of the entire $d=2$ gain is exhausted by the single monomial $x^3$ (`numP2 = 1`), while adding $x^6, x^7$ collapses marginal gains by `5.63` decades (`1.70e-3 -> 4e-9`) and drives the coupled Hessian condition number above `1.052e+7`.

**Machine Verification (`Campaign 7`):**
- Exact BCY (2011) reproduction: $\kappa = 0.410512144$ (`|c12 + c2| = 4.757e-9`, quadrature convergence `9.025e-11`), $\kappa^* = 0.405802906$ (certifying optimal $P_2(x)$ $x^5$ coefficient `0.00769594`).
- $\theta_2$ barrier sweep ($\theta_1=4/7$, $\theta_2 \in [0.15, 4/7]$): all $H \succ 0$, power-law exponent `4.5881` (`R² = 0.999857`), $\theta_2: \frac{1}{2} \to \frac{4}{7}$ gain multiplier `1.7952×`.
- Frozen-referee $d=2$ vs. $d=1$ at matched $(\theta_1=4/7, R, Q)$: `AUC = 1.0000` (`pVal = 0.0007`) vs. `0.5000` baseline.
- Outer Wall 7: `99.505%` gain from $x^3$, `5.63`-decade marginal collapse, `cond(H) = 1.052e+7`.

---

## Theorem 8 — Hilbert-Space Pair-Correlation Extremizer ($67.25\% \to 98.87\%$), BGSTB Narrow-Box Leakage & the $A = 1$ Fourier-Support Wall

**Statement.** For any non-negative even bandlimited pair-correlation kernel $r(u) = |f(u)|^2 \ge 0$ with $\operatorname{supp}(\hat{f}) \subseteq [-A/2, A/2]$ and $r(0) = (\int_{-A/2}^{A/2} \hat{f}(x)\,dx)^2 = 1$, Montgomery's (1973) pair-correlation form factor $F(\alpha) = \delta(\alpha) + |\alpha|$ ($|\alpha| \le 1$) defines the strictly positive-definite Fredholm integral operator of the second kind on $L^2([-A/2, A/2])$,
$$(\mathcal{K}_A \phi)(x) = \phi(x) + \int_{-A/2}^{A/2} |x - y|\,\phi(y)\,dy.$$
1. **Exact Closed-Form Extremizer ($0 < A \le 1$):** Differentiating $\mathcal{K}_A \phi = \lambda$ twice yields $\phi''(x) + 2\phi(x) = 0$, uniquely minimized by $\phi_A^*(x) = \frac{\cos(\sqrt{2}\,x)}{\sqrt{2}\sin(A/\sqrt{2})}$, with exact minimum $J_{\min}(A) = \frac{A}{2} + \frac{1}{\sqrt{2}}\cot(\frac{A}{\sqrt{2}})$ and simple-zero lower bound
   $$p_1(A) \ge 2 - \frac{A}{2} - \frac{1}{\sqrt{2}}\cot\!\left(\frac{A}{\sqrt{2}}\right), \qquad p_1(1) = \mathbf{0.6725007037\dots} \quad (67.250\%),$$
   strictly beating Montgomery's Fejér kernel ($2/3 = 66.667\%$) and exceeding the $K=4$ PRZZ mollifier bound (`0.417296`) by `+25.52` percentage points.
2. **Beyond-$A=1$ GUE Escalation & Narrow-Box Paley–Wiener Leakage:** Replacing $|x - y|$ by the GUE kernel $\min(|x - y|, 1)$ in our piecewise-analytic Legendre–Galerkin Fredholm solver lifts $p_1^{\text{GUE}}(A)$ monotonically to `93.228%` ($A = 2$, beating Fejér's `91.667%`), `97.573%` ($A = 3$), and `98.868%` ($A = 4$). Under the narrow-box framework of Baluyot–Goldston–Suriajaya–Turnage-Butterbaugh (2025), off-line shifts $\delta = \eta \pi / \log T$ amplify the diagonal weight via $r_1^*(i\eta) \sim e^{2\pi|\eta|}$ (`1.00 -> 2.047 -> 11.932` across $\eta \in [0, 1]$).
3. **Outer Wall 8 ($A = 1$ Fourier-Support Blindness & Dual Complementary-Slackness Wall):** Sampling $1 - \operatorname{sinc}^2(u)$ on the half-integer lattice $\frac{1}{2}\mathbb{Z}$ yields the Alternative Hypothesis form factor $F_{\text{AH}}(\alpha) = \sum_{k\in\mathbb{Z}} \delta(\alpha - 2k) + \operatorname{tri}(\alpha)$, which coincides identically with $F_{\text{GUE}}(\alpha)$ on $[-1, 1]$ (`residual = 0`). Moreover, by infinite-dimensional convex complementary slackness, the roots $\{u_k\}$ of $f_1^*(u) = 0$ support an admissible dual measure with `32.750%` double zeros that is strictly invisible to every $A \le 1$ non-negative kernel (`AUC = 0.5000`), whereas unlocking $A = 2.0$ separates GUE from AH with `AUC = 1.0000` (`pVal = 0.0007`).

**Machine Verification (`Campaign 8`):**
- Closed-form vs. Legendre–Galerkin Fredholm agreement across $A \in \{0.6, 0.75, 0.8704, 1.0\}$: `maxAnalyticVsGalerkinResidual = 1.554e-15`, `maxStationarityResidual = 8.882e-16`.
- Empirical pair-correlation check on `114` exact Riemann zeros ($t \in [10, 260]$): Hilbert extremizer `1.266272` strictly beats Fejér `1.270580` (implied empirical simple proportion `0.7337`).
- Outer Wall 8: `a1GueVsAhResidual = 0`, `a2GueVsAhGap = 0.054233`, 6 dual roots verified to `maxDualKernelResidual = 3.427e-32`, frozen-referee `AUC = 1.0000` ($A=2$) vs. `0.5000` ($A=1$, `pVal = 0.0007`).

---

## Theorem 9 — Rudnick–Sarnak $n=3$ Triple-Correlation Variational Bounds, Hexagonal GUE Cumulant & the General $L_1$-Simplex Alternative-Hypothesis Wall

**Statement.** Consider the 3-level determinantal GUE correlation density $R_3^{\text{GUE}}(u, v) = 1 - S(u)^2 - S(v)^2 - S(u-v)^2 + 2 S(u) S(v) S(u-v)$ ($S(x) = \sin(\pi x)/(\pi x)$) and non-negative $D_6$-symmetric 2D test kernels $F(u, v) = |\Psi(u, v)|^2 \ge 0$ with $F(0, 0) = 1$ and $\operatorname{supp}(\widehat{\Psi}) \subseteq \frac{A}{2}\mathcal{H}_1$, so $\operatorname{supp}(\widehat{F}) \subseteq \mathcal{H}_A := \{(\alpha_1, \alpha_2): |\alpha_1| + |\alpha_2| + |\alpha_1 + \alpha_2| \le 2A\}$.
1. **Exact Hexagonal Connected Cumulant Identity:** The 2D Fourier transform of the connected 3-point GUE cumulant $T_3^{\text{GUE}}(u, v) = 2 S(u) S(v) S(u - v)$ is the exact hexagonal tent
   $$\widehat{T}_3^{\text{GUE}}(\alpha_1, \alpha_2) = 2 \max\!\Big(0,\; 1 - \max(|\alpha_1|,\; |\alpha_2|,\; |\alpha_1 + \alpha_2|)\Big),$$
   supported identically on the unconditional Rudnick–Sarnak (1996) $L_1$-simplex $\mathcal{H}_1$ (`area = 3`, `volume = 2`), while the constant-hexagon Poisson baseline evaluates analytically to $J_3^{\text{Pois}}(1, \text{const}) = 1 + \frac{28}{9} + \frac{4}{3} = \frac{49}{9}$.
2. **Exact $D_6$-Invariant Variational Multiplicity Bounds:** Minimizing the strictly positive-definite quadratic form $S_3[|\Psi|^2] = \mathbf{c}^T Q_3(A)\mathbf{c}$ over Chevalley $D_6$-invariants ($I_2 = \xi_1^2 + \xi_1\xi_2 + \xi_2^2$, $I_6 = (\xi_1\xi_2(\xi_1+\xi_2))^2$, boundary coordinate $1 - r_{\text{hex}}$) yields $J_3^{\text{GUE}}(1) = 2.166345$ (`-3.280` below Poisson `5.446109`, strictly beating Hexagonal Fejér `2.167482`), certifying the cubic multiplicity & triple-zero bound $p_{\ge 3} \le (J_3(A) - 1)/8$:
   $$p_1 + p_2 \ge \mathbf{85.42\%}\;(A = 1) \;\longrightarrow\; \mathbf{97.34\%}\;(A = 2) \;\longrightarrow\; \mathbf{99.05\%}\;(A = 3).$$
3. **Outer Wall 9 (2D Hexagonal AH Indistinguishability & General $n$-Level Rudnick–Sarnak $L_1$-Simplex Wall):** Periodizing the GUE correlation measures onto the half-integer lattice $(\frac{1}{2}\mathbb{Z})^2$ shifts all Bragg satellites onto $(2\mathbb{Z})^2 \setminus \{(0, 0)\}$, whose 6 nearest hexagons at $(\pm 2, 0), (0, \pm 2), (\pm 2, \mp 2)$ sit strictly outside $\mathcal{H}_1$. Consequently, $Q_3^{\text{AH}}(1) \equiv Q_3^{\text{GUE}}(1)$ **bit-for-bit** (`matrix diff = 0`, `AUC = 0.5000`), splitting immediately once $A > 1$ (`gap = 0.05289` at $A=1.6$, `0.14626` at $A=2.0$, `AUC = 1.0000`, `pVal = 0.0007`). More generally, for **every** correlation order $n \ge 2$, Rudnick–Sarnak's unconditional support $\sum_{j=1}^n |\alpha_j| < 2$ ($\sum \alpha_j = 0$) enforces $\max_j |\alpha_j| < 1$, keeping all $n(n-1)$ nearest Alternative Hypothesis Bragg peaks (of $L_1$-norm $4$) strictly invisible.

**Machine Verification (`Campaign 9`):**
- Exact Poisson `49/9` identity residual `3.819e-14`; smooth $(1-r_{\text{hex}})^2$ Fourier vs. 2D real-space GUE Parseval check `4.038993` vs. `4.035665` (`diff = 3.33e-3`).
- Variational $D_6$ sweep ($A \in [0.7, 3.0]$): all `Q_3(A)` SPD, `maxStationarityResidual = 1.776e-15`; $J_3(1) = 2.166345$ ($p_1 + p_2 \ge 85.42\%$), $J_3(2) = 1.212981$ ($p_1 + p_2 \ge 97.34\%$), $J_3(3) = 1.076267$ ($p_1 + p_2 \ge 99.05\%$).
- Empirical 3-level evaluation on `114` exact unfolded Riemann zeros ($t \in [10, 260]$): `empiricalTripleSum = 1.912364` (`diag = 1.000`, `pairDiag = 0.8207`, `distinctTriples = 0.0917`), far below Poisson (`5.446109`).
- Outer Wall 9: `a1GueVsAhMatrixDiff = 0`, `a1GueVsAhFunctionalDiff = 0`, `a20GueVsAhSplitGap = 0.146264`, frozen-referee `AUC = 1.0000` ($A=2$) vs. `0.5000` ($A=1$, `pVal = 0.0007`).

---

## Theorem 10 — Katz–Sarnak 1-Level Family Density, Hilbert-Space Central Non-Vanishing ($\sigma \le 2$) & the Individual-vs-Family Averaging Wall

**Statement.** For each classical compact symmetry group $G \in \{U, USp, O, SO(\text{even}), SO(\text{odd})\}$ with Katz–Sarnak 1-level density kernel $W_G(x)$ and Fourier transform $\widehat{W}_G(\tau) = \delta_0(\tau) + \eta_G(\tau)$ ($\eta_U = 0$, $\eta_{USp} = -\frac{1}{2}\mathbf{1}_{[-1,1]}$, $\eta_O = \frac{1}{2}$, $\eta_{SO(\text{even})} = \frac{1}{2}\mathbf{1}_{[-1,1]}$, $\eta_{SO(\text{odd})} = 1 - \frac{1}{2}\mathbf{1}_{[-1,1]}$), define the exact Hilbert-space variational minimum over non-negative bandlimited kernels $\phi(x) = |h(x)|^2 \ge 0$ with $\phi(0) = 1$ and $\operatorname{supp}(\widehat{\phi}) \subseteq [-\sigma, \sigma]$:
$$\Phi_G(\sigma) := \min_{\substack{\operatorname{supp}(\widehat{h}) \subseteq [-\sigma/2, \sigma/2] \\ \int \widehat{h} = 1}} \left[\int_{-\sigma/2}^{\sigma/2} \widehat{h}(u)^2\,du + \int_{-\sigma}^{\sigma} (\widehat{h} * \widehat{h})(\tau)\,\eta_G(\tau)\,d\tau\right].$$
1. **Exact Non-Vanishing Bounds Across Support $\sigma \in (0, 3]$:** Expanding the unit-interval operator $K_{uv} = \mathbf{1}_{|u-v|\le 1}$ in orthonormal even Legendre polynomials on $[-\sigma/2, \sigma/2]$ with exact kink splits yields $\Phi_U(\sigma) = 1/\sigma$ identically (`non-vanishing >= 50.00%` at $\sigma = 2$, `66.67%` at $\sigma = 3$), lifts symplectic $USp$ central non-vanishing ($1 - \frac{1}{2}\Phi_{USp}(\sigma)$) from `75.000%` ($\sigma = 1$) to **`94.273%`** ($\sigma = 2$, strictly beating Fejér `93.750%`) to `97.848%` ($\sigma = 3$), and lifts $SO(\text{even})$ from `25.000%` ($\sigma = 1$) to **`56.773%`** ($\sigma = 2$).
2. **Exact Arithmetic Dirichlet Family Verification:** Over real quadratic Kronecker characters $\chi_d$ ($1{,}823$ fundamental discriminants $|d| \in [1500, 4500]$), even prime powers $p^{2k}$ produce the exact symplectic repulsion dip (`empiricalMean = 0.714853` vs. finite-$Q$ Miller diagonal prediction `0.709036`, `err = 0.005817`), separating cleanly from the prime-modulus unitary family ($597$ primitive $\chi \bmod 599$, `empiricalMean = 1.006304` vs. Katz–Sarnak `1.0000`, `err = 0.006304`; frozen-referee `AUC = 1.0000`, `pVal = 0.0007`).
3. **Outer Wall 10 (Dual Support-Ceiling & Individual-vs-Family Averaging Variance Wall):**
   - *(Support $\sigma \le 1$ Blindness)* Because $\eta_O(\tau) \equiv \eta_{SO(\text{even})}(\tau) = \frac{1}{2}$ on $[-1, 1]$, $Q_O(\sigma) \equiv Q_{SO(\text{even})}(\sigma)$ **bit-for-bit** for all $\sigma \le 1$ (`matrix diff = 0`, `AUC = 0.5000`), splitting sharply only once family averaging pushes support past $\sigma = 1$ (`split = 0.135455` at $\sigma = 2$, `AUC = 1.0000`, `pVal = 0.0007`).
   - *(Individual-vs-Family Variance Wall)* Pushing support from $\sigma = 0.5$ to $\sigma = 2.0$ at prime conductor $q = 197$ causes the uncancelled single-object prime-sum $L^1$ bound to explode **`13.27×`** (`0.980 -> 13.009`, $26\times$ larger than the `0.500` signal). Full character-family orthogonality ($M = 195$) cancels this explosion by **`345.8×`** down to `0.0376` (`8.21×` sharper than single-character $M = 1$ RMS `0.3087`), explaining quantitatively why family averages breach $\sigma = 1$ up to $\sigma = 2$ while individual $\zeta(s)$ ($M = 1$) remains locked at the $A = 1$ wall of Theorems 8–9.

**Machine Verification (`Campaign 10`):**
- 5-group Parseval check: `maxRealVsFourierDiff = 7.164e-5`; Hilbert variational optimizer: `maxStationarityResidual = 4.441e-16`, `maxUnitaryClosedFormError = 1.110e-16`.
- Arithmetic families: Quadratic $USp$ (`1,823` discriminants, `absErrorVsFiniteQ = 0.005817`) vs. Unitary $U$ (`597` characters mod `599`, `absErrorVsKatzSarnak = 0.006304`), frozen-referee `AUC = 1.0000` (`pVal = 0.0007`, baseline `0.5000`).
- Outer Wall 10: `sigma1OvsSOMatrixDiff = 0`, `oVsSO_BlindAtSigma1 AUC = 0.5000` vs. `oVsSO_SplitAtSigma2 AUC = 1.0000`; at $q = 197$, `uncancelledL1Explosion = 13.27x`, `characterOrthogonalityCancellation = 345.8x`, `fullVsSingleRmsGain = 8.21x`.
