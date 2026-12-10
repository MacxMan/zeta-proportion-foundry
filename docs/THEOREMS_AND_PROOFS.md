# Exact Theorems, Proofs, and Quantitative Outer Walls

**Repository:** `zeta-proportion-foundry`  
**Author:** `macxman`  
**Frozen Referee Hash:** `056deb3444e64dc9`

Every theorem below is paired with a zero-dependency executable witness in `src/campaign1..5_*.mjs` and an explicit structural outer wall documenting the exact analytic barrier beyond which current unconditional methods halt.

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
