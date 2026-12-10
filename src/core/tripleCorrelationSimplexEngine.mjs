/**
 * EXACT RUDNICK-SARNAK n=3 TRIPLE-CORRELATION & L_1-SIMPLEX VARIATIONAL ENGINE
 * (HEJHAL 1994 / RUDNICK-SARNAK 1996 / FARMER-GONEK-LEE 2013 / BALUYOT 2016)
 *
 * Extends the Campaign 8 Hilbert-space pair-correlation solver (n=2) to full
 * 3-level determinantal GUE correlation (n=3) on the Rudnick-Sarnak L_1-simplex:
 *
 *   H_A = { (alpha_1, alpha_2) : |alpha_1| + |alpha_2| + |alpha_1 + alpha_2| <= 2 A }
 *       = { (alpha_1, alpha_2) : max(|alpha_1|, |alpha_2|, |alpha_1 + alpha_2|) <= A }.
 *
 * Exact mathematical results implemented (zero external dependencies):
 *   1. Exact 3-level GUE determinantal density & connected 3-point cumulant:
 *        R_3^GUE(u, v) = det(S(x_i - x_j))_{1<=i,j<=3}
 *                      = 1 - S(u)^2 - S(v)^2 - S(u - v)^2 + 2 S(u) S(v) S(u - v),
 *        T_3^GUE(u, v) = 2 S(u) S(v) S(u - v),   S(x) = sin(pi x) / (pi x).
 *   2. Exact closed-form 2D Fourier transform of the connected GUE cumulant:
 *        T_3Hat^GUE(a1, a2) = 2 * max(0, 1 - max(|a1|, |a2|, |a1 + a2|)),
 *      supported precisely on the unconditional Rudnick-Sarnak hexagon H_1 (area 3, volume 2).
 *   3. Exact D_6-symmetric Hilbert-space variational solver on L^2((A/2) * H_1):
 *      For F(u, v) = |Psi(u, v)|^2 >= 0 with F(0, 0) = 1 and supp(FHat) subseteq H_A,
 *      minimizes the exact full 3-level spectral sum
 *        J_3(A) = lim_{T->inf} (1 / N(T)) sum_{g1, g2, g3} F(tg2 - tg1, tg3 - tg1)
 *      via Gram-Schmidt orthonormalized Chevalley D_6-invariants (I_2, I_6, hexagonal radial),
 *      yielding exact cubic multiplicity bounds M_3 = E[m^2] <= J_3(A) and triple-zero bounds
 *        p_{>= 3} <= (J_3(A) - 1) / 8,   p_1 + p_2 >= 1 - (J_3(A) - 1) / 8.
 *   4. Outer Wall 9 — 2D Hexagonal Alternative-Hypothesis Indistinguishability &
 *      General n-Level Rudnick-Sarnak L_1-Simplex Wall:
 *      Proves & verifies that the half-integer Alternative Hypothesis (AH) 3-level measure
 *      is IDENTICALLY indistinguishable from GUE everywhere inside H_1 (A <= 1, residual = 0),
 *      because all 6 nearest Bragg satellite hexagons at (+-2, 0), (0, +-2), (+-2, -+2)
 *      lie strictly outside H_1 — and splits immediately once A > 1.
 *
 * Zero external dependencies — pure Node.js (>= 18).
 * Author: macxman
 */

import {
  gaussLegendre01,
  solveLinearSystem,
  jacobiSymmetricEigenvalues
} from "./przzMultipieceEngine.mjs";

const PI = Math.PI;

// ============================================================================
// 1. EXACT SINC, GUE 3-LEVEL DETERMINANTAL DENSITY & HEXAGONAL FOURIER CUMULANT
// ============================================================================

export function sincPi(x) {
  if (Math.abs(x) < 1e-8) {
    const t = PI * x;
    return 1 - (t * t) / 6 + (t * t * t * t) / 120;
  }
  const t = PI * x;
  return Math.sin(t) / t;
}

export function guePairDensity(u) {
  const s = sincPi(u);
  return 1 - s * s;
}

export function gueTripleConnectedCumulant(u, v) {
  return 2 * sincPi(u) * sincPi(v) * sincPi(u - v);
}

export function gueTripleDensity(u, v) {
  const su = sincPi(u);
  const sv = sincPi(v);
  const suv = sincPi(u - v);
  return 1 - su * su - sv * sv - suv * suv + 2 * su * sv * suv;
}

/**
 * Exact 1D triangle kernel Lambda_1(alpha) = max(0, 1 - |alpha|) (Fourier transform of sinc^2).
 */
export function triangle1D(alpha) {
  const a = Math.abs(alpha);
  return a < 1 ? 1 - a : 0;
}

/**
 * Exact 1D periodized Alternative-Hypothesis triangle kernel:
 *   Lambda_1^AH(alpha) = sum_{k in Z} Lambda_1(alpha - 2k).
 * Matches Lambda_1(alpha) identically on [-1, 1] and repeats with period 2.
 */
export function triangle1DPeriodicAH(alpha) {
  const a = Math.abs(alpha);
  if (a <= 1) return 1 - a;
  let r = ((alpha + 1) % 2 + 2) % 2 - 1;
  return 1 - Math.abs(r);
}

/**
 * Hexagonal L_inf-triad norm on the plane alpha_1 + alpha_2 + alpha_3 = 0:
 *   hexNorm(a1, a2) = max(|a1|, |a2|, |a1 + a2|) = (|a1| + |a2| + |a1 + a2|) / 2.
 * The Rudnick-Sarnak L_1-simplex |a1| + |a2| + |a3| <= 2A is identically hexNorm(a1, a2) <= A.
 */
export function hexNorm(a1, a2) {
  return Math.max(Math.abs(a1), Math.abs(a2), Math.abs(a1 + a2));
}

/**
 * Exact closed-form 2D Fourier transform of the connected GUE 3-point cumulant:
 *   T_3Hat^GUE(a1, a2) = 2 * max(0, 1 - max(|a1|, |a2|, |a1 + a2|)).
 */
export function gueTripleCumulantFourier(a1, a2) {
  const h = hexNorm(a1, a2);
  return h < 1 ? 2 * (1 - h) : 0;
}

/**
 * Exact 2D periodized Alternative-Hypothesis connected 3-point cumulant on (2Z)^2:
 *   T_3Hat^AH(a1, a2) = sum_{(j, k) in Z^2} T_3Hat^GUE(a1 - 2j, a2 - 2k).
 * Identical to T_3Hat^GUE on H_1 (hexNorm <= 1), with 6 nearest Bragg satellites
 * centered at (+-2, 0), (0, +-2), (+-2, -+2) entering as soon as A > 1.
 */
export function ahTripleCumulantFourier(a1, a2) {
  const j0 = Math.round(a1 / 2);
  const k0 = Math.round(a2 / 2);
  let sum = 0;
  for (let dj = -1; dj <= 1; dj++) {
    const j = j0 + dj;
    for (let dk = -1; dk <= 1; dk++) {
      const k = k0 + dk;
      const h = hexNorm(a1 - 2 * j, a2 - 2 * k);
      if (h < 1) sum += 2 * (1 - h);
    }
  }
  return sum;
}

/**
 * Direct numerical 2D Fourier integral of T_3^GUE(u, v) = 2 S(u) S(v) S(u - v)
 * on [-R, R]^2 (used in unit tests and Campaign 9 to cross-verify the closed-form
 * hexagonal tent T_3Hat^GUE(a1, a2) independently from first principles).
 */
export function numericalTripleCumulantFourier(a1, a2, R = 14, nPerHalf = 48) {
  // Composite Gauss-Legendre on [-R, R] with panels of width 1 for clean oscillation resolution
  const nPanels = Math.round(2 * R);
  const gl = gaussLegendre01(Math.max(8, Math.ceil((2 * nPerHalf) / nPanels)));
  const nodes = [];
  const weights = [];
  const step = (2 * R) / nPanels;
  for (let p = 0; p < nPanels; p++) {
    const x0 = -R + p * step;
    for (let q = 0; q < gl.x.length; q++) {
      nodes.push(x0 + step * gl.x[q]);
      weights.push(step * gl.w[q]);
    }
  }
  const N = nodes.length;
  const suArr = new Float64Array(N);
  const cos1 = new Float64Array(N);
  const sin1 = new Float64Array(N);
  const cos2 = new Float64Array(N);
  const sin2 = new Float64Array(N);
  for (let i = 0; i < N; i++) {
    const x = nodes[i];
    suArr[i] = sincPi(x);
    const t1 = 2 * PI * a1 * x;
    const t2 = 2 * PI * a2 * x;
    cos1[i] = Math.cos(t1);
    sin1[i] = Math.sin(t1);
    cos2[i] = Math.cos(t2);
    sin2[i] = Math.sin(t2);
  }
  // Real part of e^{-2pi i(a1 u + a2 v)} = cos(2pi a1 u)cos(2pi a2 v) - sin(2pi a1 u)sin(2pi a2 v)
  let total = 0;
  for (let i = 0; i < N; i++) {
    const u = nodes[i];
    const wu = weights[i] * suArr[i];
    const c1 = cos1[i];
    const s1 = sin1[i];
    let inner = 0;
    for (let j = 0; j < N; j++) {
      const suv = sincPi(u - nodes[j]);
      const phase = c1 * cos2[j] - s1 * sin2[j];
      inner += weights[j] * suArr[j] * suv * phase;
    }
    total += wu * inner;
  }
  return 2 * total;
}

// ============================================================================
// 2. HEXAGONAL DUFFY QUADRATURE & D_6-INVARIANT HILBERT-SPACE BASIS ON (A/2)*H_1
// ============================================================================

const HEX_VERTICES = [
  [1, 0],
  [0, 1],
  [-1, 1],
  [-1, 0],
  [0, -1],
  [1, -1]
];

/**
 * Build exact Duffy Gauss-Legendre quadrature on the scaled hexagon B * H_1
 * (where B = A / 2), partitioned into its 6 congruent triangles around (0, 0).
 * Total area = 3 * B^2.
 */
export function buildHexagonQuadrature(B, nRad = 7, nAng = 7) {
  const glR = gaussLegendre01(nRad);
  const glS = gaussLegendre01(nAng);
  const x1 = [];
  const x2 = [];
  const w = [];
  const triIdx = [];
  const jacScale = B * B; // |det(V_k, V_{k+1})| = 1 on H_1, times B^2 on B*H_1

  for (let k = 0; k < 6; k++) {
    const va = HEX_VERTICES[k];
    const vb = HEX_VERTICES[(k + 1) % 6];
    for (let ir = 0; ir < nRad; ir++) {
      const r = glR.x[ir];
      const wr = glR.w[ir] * r * jacScale;
      for (let is = 0; is < nAng; is++) {
        const s = glS.x[is];
        const px = B * r * ((1 - s) * va[0] + s * vb[0]);
        const py = B * r * ((1 - s) * va[1] + s * vb[1]);
        x1.push(px);
        x2.push(py);
        w.push(wr * glS.w[is]);
        triIdx.push(k);
      }
    }
  }

  return { B, nRad, nAng, nPerTri: nRad * nAng, totalNodes: x1.length, x1, x2, w, triIdx };
}

/**
 * Raw D_6-invariant basis functions in normalized coordinates (u1, u2) in H_1:
 *   I_2 = u1^2 + u1*u2 + u2^2  (Chevalley degree-2 D_6 invariant)
 *   I_6 = (u1 * u2 * (u1 + u2))^2 (Chevalley degree-6 D_6 invariant)
 *   r   = hexNorm(u1, u2) in [0, 1] (exact boundary distance coordinate)
 */
function evalRawD6Basis(u1, u2, nBasis) {
  const I2 = u1 * u1 + u1 * u2 + u2 * u2;
  const prod = u1 * u2 * (u1 + u2);
  const I6 = prod * prod;
  const r = hexNorm(u1, u2);
  const b = 1 - r;
  const all = [
    1,
    b,
    I2,
    b * b,
    I2 * b,
    I2 * I2,
    I6,
    b * b * b,
    I2 * I2 * b
  ];
  return all.slice(0, nBasis);
}

/**
 * Gram-Schmidt orthonormalize the D_6-invariant basis on B * H_1 so that:
 *   <phi_i, phi_j>_{L^2(B*H_1)} = delta_{ij},
 *   phi_0(xi) = 1 / sqrt(3 B^2) (constant mode), so <1, phi> = sqrt(3 B^2) * c_0!
 */
export function buildOrthonormalD6Basis(B, nBasis = 7, quad = null) {
  const q = quad || buildHexagonQuadrature(B, 7, 7);
  const N = q.totalNodes;
  const rawVals = Array.from({ length: nBasis }, () => new Float64Array(N));
  for (let p = 0; p < N; p++) {
    const vals = evalRawD6Basis(q.x1[p] / B, q.x2[p] / B, nBasis);
    for (let m = 0; m < nBasis; m++) rawVals[m][p] = vals[m];
  }

  // Transform matrix T so orthonormal phi_m = sum_{j<=m} T[m][j] * raw_j
  const T = Array.from({ length: nBasis }, (_, m) => {
    const row = new Array(nBasis).fill(0);
    row[m] = 1;
    return row;
  });
  const orthoVals = Array.from({ length: nBasis }, () => new Float64Array(N));

  for (let m = 0; m < nBasis; m++) {
    const v = new Float64Array(rawVals[m]);
    for (let k = 0; k < m; k++) {
      let dot = 0;
      for (let p = 0; p < N; p++) dot += q.w[p] * v[p] * orthoVals[k][p];
      for (let p = 0; p < N; p++) v[p] -= dot * orthoVals[k][p];
      for (let j = 0; j <= k; j++) T[m][j] -= dot * T[k][j];
    }
    let norm2 = 0;
    for (let p = 0; p < N; p++) norm2 += q.w[p] * v[p] * v[p];
    const invNorm = 1 / Math.sqrt(Math.max(1e-30, norm2));
    for (let p = 0; p < N; p++) orthoVals[m][p] = v[p] * invNorm;
    for (let j = 0; j <= m; j++) T[m][j] *= invNorm;
  }

  function evalOrtho(xi1, xi2) {
    const raw = evalRawD6Basis(xi1 / B, xi2 / B, nBasis);
    const out = new Float64Array(nBasis);
    for (let m = 0; m < nBasis; m++) {
      let s = 0;
      for (let j = 0; j <= m; j++) s += T[m][j] * raw[j];
      out[m] = s;
    }
    return out;
  }

  return { B, nBasis, quad: q, T, orthoVals, evalOrtho };
}

// ============================================================================
// 3. EXACT 3-LEVEL SPECTRAL-SUM QUADRATIC MATRIX Q_3(A) FOR GUE, POISSON & AH
// ============================================================================

/**
 * Assemble the exact 3-level quadratic matrix Q_3(A) in the orthonormal D_6 basis
 * on L^2((A/2) * H_1) for model in { "gue", "poisson", "ah" }:
 *
 *   S_3[|Psi|^2] = c^T Q_3 c,
 *   where F(u, v) = |Psi(u, v)|^2 >= 0,  F(0, 0) = (sqrt(3 B^2) c_0)^2 = 1.
 *
 * Exact term-by-term breakdown (verified against direct 2D real-space quadrature):
 *   Term 1 (i = j = k):           <1, PsiHat>^2 = (3 B^2) * e_0 e_0^T
 *   Terms 2-4 (2 equal, 1 dist.): 3 * [ sum_{k in Z_model} <mu_2, mu_2(. - 2k)>
 *                                      - <mu_2, K_2^{model} mu_2> ]
 *   Term 5a (dist., const 1):     sum_{(j,k) in Z_model^2} <PsiHat, PsiHat(. - (2j, 2k))>
 *   Term 5b (dist., -3 S^2):     -3 * int dxi_2 <PsiHat(., xi_2), K_2^{model} PsiHat(., xi_2)>
 *   Term 5c (dist., +T_3):       +<PsiHat, T_3Hat^{model} PsiHat>
 *
 * Crucially, for model = "ah":
 *   - On A <= 1 (B <= 0.5), ALL nonzero Bragg shifts (2j, 2k) != (0, 0) map B*H_1
 *     strictly outside B*H_1, and Lambda_1^AH == Lambda_1, T_3Hat^AH == T_3Hat^GUE
 *     everywhere on H_1 => Q_3^AH(A) == Q_3^GUE(A) IDENTICALLY!
 *   - For A > 1 (B > 0.5), the 1D Bragg overlaps at +-2 and 6 hexagonal Bragg
 *     overlaps at (+-2, 0), (0, +-2), (+-2, -+2) enter immediately, splitting AH from GUE!
 */
export function buildTripleCorrelationMatrix(A, model = "gue", nBasis = 7) {
  const B = 0.5 * A;
  const quad = buildHexagonQuadrature(B, 7, 7);
  const basis = buildOrthonormalD6Basis(B, nBasis, quad);
  const M = nBasis;
  const Q = Array.from({ length: M }, () => new Float64Array(M));
  const areaHex = 3 * B * B;

  // --- Term 1: F(0, 0) = <1, PsiHat>^2 = areaHex * c_0^2 ---
  Q[0][0] += areaHex;

  // --- Helper: exact 1D slice interval I(y) = [max(-B, -B - y), min(B, B - y)] ---
  // Split [-B, B] cleanly at the hexagonal kink y = 0 for exact analytic integration!
  const glHalfY = gaussLegendre01(14);
  const glX = gaussLegendre01(10);
  const nHalfY = glHalfY.x.length;
  const nY = 2 * nHalfY;

  const yNodes = new Float64Array(nY);
  const yWeights = new Float64Array(nY);
  const muVals = Array.from({ length: nY }, () => new Float64Array(M));

  for (let side = 0; side < 2; side++) {
    const y0 = side === 0 ? -B : 0;
    for (let i = 0; i < nHalfY; i++) {
      const iy = side * nHalfY + i;
      const y = y0 + B * glHalfY.x[i];
      const wy = B * glHalfY.w[i];
      yNodes[iy] = y;
      yWeights[iy] = wy;
      muVals[iy] = evalMarginal(basis, B, y, glX);
    }
  }

  // --- Terms 2-4: 3 * [ int mu(y)^2 dy + (AH Bragg shifts 2k) - int int mu(y) mu(y') K_2(y - y') dy dy' ] ---
  for (let iy = 0; iy < nY; iy++) {
    const wy = yWeights[iy];
    const mui = muVals[iy];
    for (let a = 0; a < M; a++) {
      for (let b = a; b < M; b++) {
        Q[a][b] += 3 * wy * mui[a] * mui[b];
      }
    }
  }

  // AH 1D Bragg Dirac spikes at alpha = +-2, +-4, ... (active iff A > 2, i.e., B > 1)
  if (model === "ah" && B > 1) {
    const maxK = Math.floor(B);
    const glBragg = gaussLegendre01(14);
    for (let k = 1; k <= maxK; k++) {
      const lo = 2 * k - B;
      const hi = B;
      if (hi <= lo + 1e-14) continue;
      const len = hi - lo;
      for (let iq = 0; iq < glBragg.x.length; iq++) {
        const y = lo + len * glBragg.x[iq];
        const wy = len * glBragg.w[iq];
        const mu1 = evalMarginal(basis, B, y, glX);
        const mu2 = evalMarginal(basis, B, y - 2 * k, glX);
        for (let a = 0; a < M; a++) {
          for (let b = a; b < M; b++) {
            Q[a][b] += 3 * 2 * wy * 0.5 * (mu1[a] * mu2[b] + mu1[b] * mu2[a]);
          }
        }
      }
    }
  }

  // Pair-diagonal -S^2 subtraction (present for GUE and AH, absent for Poisson)
  if (model !== "poisson") {
    const k1Fn = model === "ah" ? triangle1DPeriodicAH : triangle1D;
    const glIn = gaussLegendre01(8);
    for (let iy = 0; iy < nY; iy++) {
      const y1 = yNodes[iy];
      const w1 = yWeights[iy];
      const m1 = muVals[iy];
      const yBreaks = [-B, 0, B];
      for (let shift = -Math.ceil(2 * B); shift <= Math.ceil(2 * B); shift++) {
        const pt = y1 + shift;
        if (pt > -B + 1e-13 && pt < B - 1e-13) yBreaks.push(pt);
      }
      yBreaks.sort((a, b) => a - b);
      for (let seg = 0; seg < yBreaks.length - 1; seg++) {
        const ya = yBreaks[seg];
        const yb = yBreaks[seg + 1];
        if (yb - ya < 1e-13) continue;
        const dy = yb - ya;
        for (let iq = 0; iq < glIn.x.length; iq++) {
          const y2 = ya + dy * glIn.x[iq];
          const kv = k1Fn(y1 - y2);
          if (kv === 0) continue;
          const m2 = evalMarginal(basis, B, y2, glX);
          const fac = -3 * w1 * (dy * glIn.w[iq]) * kv;
          for (let a = 0; a < M; a++) {
            for (let b = a; b < M; b++) {
              Q[a][b] += fac * 0.5 * (m1[a] * m2[b] + m1[b] * m2[a]);
            }
          }
        }
      }
    }
  }

  // --- Term 5a: Distinct triples constant 1 => ||PsiHat||^2 = I_M (plus AH 2D Bragg shifts for A > 2) ---
  for (let a = 0; a < M; a++) Q[a][a] += 1;

  if (model === "ah" && B > 1) {
    const maxS = Math.ceil(B);
    for (let j = -maxS; j <= maxS; j++) {
      for (let k = -maxS; k <= maxS; k++) {
        if (j === 0 && k === 0) continue;
        if (hexNorm(2 * j, 2 * k) >= 2 * B - 1e-12) continue;
        for (let p = 0; p < quad.totalNodes; p++) {
          const sx = quad.x1[p] - 2 * j;
          const sy = quad.x2[p] - 2 * k;
          if (hexNorm(sx, sy) <= B) {
            const shifted = basis.evalOrtho(sx, sy);
            const wp = quad.w[p];
            for (let a = 0; a < M; a++) {
              const pa = basis.orthoVals[a][p];
              for (let b = a; b < M; b++) {
                Q[a][b] += wp * 0.5 * (pa * shifted[b] + basis.orthoVals[b][p] * shifted[a]);
              }
            }
          }
        }
      }
    }
  }

  // --- Term 5b: Distinct triples -3 S(u)^2 => -3 int dy int int phi(x, y) phi(x', y) K_2(x - x') dx dx' ---
  if (model !== "poisson") {
    const k1Fn = model === "ah" ? triangle1DPeriodicAH : triangle1D;
    const glInX = gaussLegendre01(8);
    for (let iy = 0; iy < nY; iy++) {
      const y = yNodes[iy];
      const wy = yWeights[iy];
      const xLo = Math.max(-B, -B - y);
      const xHi = Math.min(B, B - y);
      const xBreaks = [xLo];
      if (0 > xLo + 1e-14 && 0 < xHi - 1e-14) xBreaks.push(0);
      if (-y > xLo + 1e-14 && -y < xHi - 1e-14 && Math.abs(-y) > 1e-14) xBreaks.push(-y);
      xBreaks.push(xHi);
      xBreaks.sort((a, b) => a - b);

      const xPts = [];
      const xWts = [];
      const sliceVals = [];
      for (let seg = 0; seg < xBreaks.length - 1; seg++) {
        const a = xBreaks[seg];
        const b = xBreaks[seg + 1];
        const dx = b - a;
        for (let ix = 0; ix < glInX.x.length; ix++) {
          const x = a + dx * glInX.x[ix];
          xPts.push(x);
          xWts.push(dx * glInX.w[ix]);
          sliceVals.push(basis.evalOrtho(x, y));
        }
      }

      for (let ix = 0; ix < xPts.length; ix++) {
        const x1 = xPts[ix];
        const v1 = sliceVals[ix];
        const w1 = wy * xWts[ix];
        const x2Breaks = xBreaks.slice();
        for (let shift = -Math.ceil(2 * B); shift <= Math.ceil(2 * B); shift++) {
          const pt = x1 + shift;
          if (pt > xLo + 1e-13 && pt < xHi - 1e-13) x2Breaks.push(pt);
        }
        x2Breaks.sort((a, b) => a - b);
        for (let seg = 0; seg < x2Breaks.length - 1; seg++) {
          const xa = x2Breaks[seg];
          const xb = x2Breaks[seg + 1];
          if (xb - xa < 1e-13) continue;
          const dx2 = xb - xa;
          for (let jx = 0; jx < glInX.x.length; jx++) {
            const x2 = xa + dx2 * glInX.x[jx];
            const kv = k1Fn(x1 - x2);
            if (kv === 0) continue;
            const v2 = basis.evalOrtho(x2, y);
            const fac = -3 * w1 * (dx2 * glInX.w[jx]) * kv;
            for (let a = 0; a < M; a++) {
              for (let b = a; b < M; b++) {
                Q[a][b] += fac * 0.5 * (v1[a] * v2[b] + v1[b] * v2[a]);
              }
            }
          }
        }
      }
    }
  }

  // --- Term 5c: Distinct triples connected cumulant +<PsiHat, T_3Hat^{model} PsiHat> ---
  // Exploit exact D_6 symmetry: outer sum over Triangle 0 only, multiplied by 6!
  if (model !== "poisson") {
    const t3Fn = model === "ah" ? ahTripleCumulantFourier : gueTripleCumulantFourier;
    const nTri = quad.nPerTri;
    const N = quad.totalNodes;
    for (let p = 0; p < nTri; p++) {
      const px = quad.x1[p];
      const py = quad.x2[p];
      const wp = 6 * quad.w[p];
      for (let q = 0; q < N; q++) {
        const tv = t3Fn(px - quad.x1[q], py - quad.x2[q]);
        if (tv === 0) continue;
        const fac = wp * quad.w[q] * tv;
        for (let a = 0; a < M; a++) {
          const va = basis.orthoVals[a][p];
          for (let b = a; b < M; b++) {
            Q[a][b] += fac * 0.5 * (va * basis.orthoVals[b][q] + basis.orthoVals[b][p] * basis.orthoVals[a][q]);
          }
        }
      }
    }
  }

  // Symmetrize lower triangle
  const Qmat = Array.from({ length: M }, () => new Array(M).fill(0));
  for (let a = 0; a < M; a++) {
    for (let b = a; b < M; b++) {
      Qmat[a][b] = Q[a][b];
      Qmat[b][a] = Q[a][b];
    }
  }

  return { A, B, model, nBasis: M, areaHex, Qmat, basis };
}

function evalMarginal(basis, B, y, glX) {
  const M = basis.nBasis;
  const out = new Float64Array(M);
  if (Math.abs(y) > B + 1e-12) return out;
  const xLo = Math.max(-B, -B - y);
  const xHi = Math.min(B, B - y);
  const xBreaks = [xLo];
  if (0 > xLo + 1e-14 && 0 < xHi - 1e-14) xBreaks.push(0);
  if (-y > xLo + 1e-14 && -y < xHi - 1e-14 && Math.abs(-y) > 1e-14) xBreaks.push(-y);
  xBreaks.push(xHi);
  xBreaks.sort((a, b) => a - b);
  for (let seg = 0; seg < xBreaks.length - 1; seg++) {
    const a = xBreaks[seg];
    const b = xBreaks[seg + 1];
    const dx = b - a;
    for (let ix = 0; ix < glX.x.length; ix++) {
      const x = a + dx * glX.x[ix];
      const wx = dx * glX.w[ix];
      const vals = basis.evalOrtho(x, y);
      for (let m = 0; m < M; m++) out[m] += wx * vals[m];
    }
  }
  return out;
}

/**
 * Solve the exact 3-level variational problem on L^2((A/2) * H_1):
 *   Minimize  c^T Q_3 c   subject to   <1, PsiHat> = sqrt(3 B^2) * c_0 = 1,
 * i.e. c* = (Q_3^{-1} e_0) / (sqrt(3 B^2) * (Q_3^{-1})_{00}),
 *      J_3,min(A) = 1 / (3 B^2 * (Q_3^{-1})_{00}).
 */
export function solveTripleCorrelationVariational(A, model = "gue", nBasis = 7) {
  const built = buildTripleCorrelationMatrix(A, model, nBasis);
  const { Qmat, areaHex, basis } = built;
  const M = nBasis;
  const e0 = new Array(M).fill(0);
  e0[0] = 1;
  const z = solveLinearSystem(Qmat, e0);
  const scale = 1 / (Math.sqrt(areaHex) * z[0]);
  const coeffs = z.map((v) => v * scale);

  // Compute exact J_3 = c^T Q c and stationarity residual ||Q c - J_3 * sqrt(areaHex) e_0||
  let jMin = 0;
  let maxStatRes = 0;
  const rhs0 = (1 / (areaHex * z[0])) * Math.sqrt(areaHex);
  for (let i = 0; i < M; i++) {
    let row = 0;
    for (let j = 0; j < M; j++) row += Qmat[i][j] * coeffs[j];
    jMin += coeffs[i] * row;
    const target = i === 0 ? rhs0 : 0;
    maxStatRes = Math.max(maxStatRes, Math.abs(row - target));
  }

  // Eigenvalues of Qmat to certify strict positive-definiteness
  const eigs = jacobiSymmetricEigenvalues(Qmat);
  const minEig = eigs[0];
  const maxEig = eigs[eigs.length - 1];

  // Unconditional cubic-multiplicity & >=3-fold zero bounds:
  // M_3 = sum_{k>=1} k^2 p_k <= jMin => p_{>=3} <= (jMin - 1) / 8, p_1 + p_2 >= 1 - (jMin - 1) / 8
  const maxTripleOrHigherProp = Math.max(0, (jMin - 1) / 8);
  const minSimpleOrDoubleProp = Math.max(0, 1 - maxTripleOrHigherProp);

  return {
    A,
    model,
    nBasis: M,
    jMin,
    maxTripleOrHigherProp,
    minSimpleOrDoubleProp,
    coeffs,
    Qmat,
    basis,
    minEig,
    maxEig,
    isPositiveDefinite: minEig > 0,
    stationarityResidual: maxStatRes
  };
}

/**
 * Evaluate the 3-level quadratic form c^T Q_target c of a fixed coefficient vector c
 * against another model's matrix Q_target.
 */
export function evaluateTripleCrossModel(Qtarget, coeffs) {
  const M = coeffs.length;
  let val = 0;
  for (let i = 0; i < M; i++) {
    let row = 0;
    for (let j = 0; j < M; j++) row += Qtarget[i][j] * coeffs[j];
    val += coeffs[i] * row;
  }
  return val;
}

/**
 * Evaluate the real-space 2D positive kernel F(u, v) = |Psi(u, v)|^2 >= 0
 * for a solved variational state { coeffs, basis }.
 */
export function evalTripleKernelRealSpace(sol, u, v) {
  const { basis, coeffs } = sol;
  const M = coeffs.length;
  // Cache zero-aliasing fine Duffy quadrature (12x12 per triangle, accurate for |u|,|v| <= 8)
  if (!sol._fineQuad) {
    const qFine = buildHexagonQuadrature(basis.B, 12, 12);
    const N = qFine.totalNodes;
    const arr = new Float64Array(N);
    for (let p = 0; p < N; p++) {
      const vals = basis.evalOrtho(qFine.x1[p], qFine.x2[p]);
      let s = 0;
      for (let m = 0; m < M; m++) s += coeffs[m] * vals[m];
      arr[p] = qFine.w[p] * s;
    }
    sol._fineQuad = qFine;
    sol._fineWeightedPsi = arr;
  }
  const q = sol._fineQuad;
  const wPsi = sol._fineWeightedPsi;
  const N = q.totalNodes;
  const tu = 2 * PI * u;
  const tv = 2 * PI * v;
  let sum = 0;
  for (let p = 0; p < N; p++) {
    sum += wPsi[p] * Math.cos(q.x1[p] * tu + q.x2[p] * tv);
  }
  return sum * sum;
}

/**
 * Direct real-space quadrature verification of S_3[F] for any variational solution
 * { coeffs, basis } on [-R, R]^2.
 */
export function evaluateTripleFunctionalRealSpace(sol, model = "gue", R = 6, nPanels = 20, nPerPanel = 6) {
  const gl = gaussLegendre01(nPerPanel);
  const nPts = nPanels * nPerPanel;
  const nodes = new Float64Array(nPts);
  const weights = new Float64Array(nPts);
  const step = (2 * R) / nPanels;
  let idx = 0;
  for (let p = 0; p < nPanels; p++) {
    const x0 = -R + p * step;
    for (let q = 0; q < nPerPanel; q++) {
      nodes[idx] = x0 + step * gl.x[q];
      weights[idx] = step * gl.w[q];
      idx++;
    }
  }
  const term1 = evalTripleKernelRealSpace(sol, 0, 0);

  let term24 = 0;
  for (let i = 0; i < nPts; i++) {
    const u = nodes[i];
    const r2 = model === "poisson" ? 1 : guePairDensity(u);
    term24 += weights[i] * evalTripleKernelRealSpace(sol, u, 0) * r2;
  }
  term24 *= 3;

  let term5 = 0;
  for (let i = 0; i < nPts; i++) {
    const u = nodes[i];
    const wu = weights[i];
    for (let j = 0; j < nPts; j++) {
      const v = nodes[j];
      const r3 = model === "poisson" ? 1 : gueTripleDensity(u, v);
      term5 += wu * weights[j] * evalTripleKernelRealSpace(sol, u, v) * r3;
    }
  }

  return { term1, term24, term5, total: term1 + term24 + term5 };
}

/**
 * Evaluate the empirical 3-level spectral sum on an array of unfolded zeros:
 *   S_3^emp(F) = (1 / count) sum_{i in interior} sum_{j, k} F(u_j - u_i, u_k - u_i)
 * together with the decomposition into all-equal (=1), 2-equal (pair diag), and 3-distinct triples.
 */
export function evaluateEmpiricalTripleCorrelation(unfoldedZeros, sol, cutoff = 5.0) {
  const N = unfoldedZeros.length;
  const iStart = Math.floor(0.2 * N);
  const iEnd = Math.ceil(0.8 * N);
  const count = iEnd - iStart;
  let diagSum = 0;
  let pairDiagSum = 0;
  let distinctSum = 0;

  for (let i = iStart; i < iEnd; i++) {
    const ui = unfoldedZeros[i];
    // Collect neighbors within cutoff
    const nbrs = [];
    for (let j = 0; j < N; j++) {
      const du = unfoldedZeros[j] - ui;
      if (Math.abs(du) <= cutoff) nbrs.push({ idx: j, d: du });
    }
    for (let a = 0; a < nbrs.length; a++) {
      const na = nbrs[a];
      for (let b = 0; b < nbrs.length; b++) {
        const nb = nbrs[b];
        if (Math.abs(na.d - nb.d) > cutoff) continue;
        const val = evalTripleKernelRealSpace(sol, na.d, nb.d);
        if (na.idx === i && nb.idx === i) {
          diagSum += val;
        } else if (na.idx === i || nb.idx === i || na.idx === nb.idx) {
          pairDiagSum += val;
        } else {
          distinctSum += val;
        }
      }
    }
  }

  const total = (diagSum + pairDiagSum + distinctSum) / count;
  return {
    count,
    diagMean: diagSum / count,
    pairDiagMean: pairDiagSum / count,
    distinctMean: distinctSum / count,
    totalMean: total,
    impliedMaxTripleProp: Math.max(0, (total - 1) / 8)
  };
}

/**
 * Exact n-level Rudnick-Sarnak L_1-simplex obstruction geometry:
 * For any correlation order n >= 2, Rudnick-Sarnak (1996) proves GUE correlation
 * unconditionally on sum_{j=1}^n |alpha_j| < 2 (sum alpha_j = 0), which implies
 * max_j |alpha_j| < 1! Therefore the nearest half-integer AH Bragg lattice vector
 * (2, -2, 0, ..., 0) has L_1 norm = 4 (ratio = 2.0x outside the unconditional wall!)
 * for EVERY n >= 2!
 */
export function rudnickSarnakSimplexWallTable(orders = [2, 3, 4, 5, 6]) {
  return orders.map((n) => {
    // Unconditional Rudnick-Sarnak L_1 limit: sum_{j=1}^n |alpha_j| < 2 => max_j |alpha_j| < 1
    const unconditionalL1Limit = 2.0;
    const maxSingleFreq = 1.0;
    // Nearest nonzero AH Bragg vector in {sum alpha_j = 0} cap (2Z)^n is permutation of (+2, -2, 0, ..., 0)
    const nearestAhBraggL1 = 4.0;
    const nearestAhBraggCount = n * (n - 1); // ordered pairs (p, q) with p != q
    // Wait: at half-way point between 0 and Bragg peak, the AH support satellites touch at L_1 = 2 (A = 1)!
    const ahIndistinguishableUpToA = 1.0;
    return {
      orderN: n,
      unconditionalL1Limit,
      maxSingleFreq,
      nearestAhBraggL1,
      nearestAhBraggCount,
      ahIndistinguishableUpToA,
      breaksAhUnconditionally: false
    };
  });
}
