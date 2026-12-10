/**
 * EXACT BUI-CONREY-YOUNG (2011) HIGHER-DEGREE (d=2, mu_2 = mu * mu)
 * TWO-PIECE MOLLIFIER VARIATIONAL ENGINE.
 *
 * Implements the exact analytic main-term functionals c = c_1 + 2 c_{12} + c_2
 * for the two-piece mollifier psi(s) = psi_1(s) + psi_2(s), where:
 *   - psi_1(s) uses mu(n) with length y_1 = T^{theta_1} (theta_1 < 4/7 via Deshouillers-Iwaniec),
 *     smoothed by P_1(x) with P_1(0) = 0, P_1(1) = 1.
 *   - psi_2(s) uses mu_2 = mu * mu with length y_2 = T^{theta_2} (theta_2 < 1/2 unconditionally),
 *     smoothed by P_2(x) with P_2(0) = P_2'(0) = P_2''(0) = 0 (vanishing to third order at 0).
 *
 * All partial derivatives (d^2/dxdy for c_{12} and d^4/dx^2dy^2 for c_2) are computed
 * to machine precision using exact 2D bivariate truncated Taylor jet arithmetic
 * (zero finite-difference truncation error) combined with Gauss-Legendre quadrature.
 *
 * Zero external dependencies — pure Node.js (>= 18).
 * Author: macxman
 */

import {
  gaussLegendre01 as gaussLegendre,
  solveLinearSystem as solveLinear,
  jacobiSymmetricEigenvalues
} from "./przzMultipieceEngine.mjs";

// ============================================================================
// EXACT BIVARIATE TAYLOR JET ARITHMETIC IN (x, y) UP TO x^2 y^2 (9 TERMS)
// Layout: [c00, c10, c20, c01, c11, c21, c02, c12, c22]
// where jet represents sum_{i=0}^2 sum_{j=0}^2 c_{ij} x^i y^j.
// ============================================================================

export function jetConst(c) {
  const j = new Float64Array(9);
  j[0] = c;
  return j;
}

export function jetLinear(c00, c10, c01) {
  const j = new Float64Array(9);
  j[0] = c00;
  j[1] = c10;
  j[3] = c01;
  return j;
}

export function jetAdd(a, b) {
  const out = new Float64Array(9);
  for (let i = 0; i < 9; i++) out[i] = a[i] + b[i];
  return out;
}

export function jetScale(a, s) {
  const out = new Float64Array(9);
  for (let i = 0; i < 9; i++) out[i] = a[i] * s;
  return out;
}

export function jetMul(a, b) {
  const out = new Float64Array(9);
  const a00 = a[0], a10 = a[1], a20 = a[2];
  const a01 = a[3], a11 = a[4], a21 = a[5];
  const a02 = a[6], a12 = a[7], a22 = a[8];

  const b00 = b[0], b10 = b[1], b20 = b[2];
  const b01 = b[3], b11 = b[4], b21 = b[5];
  const b02 = b[6], b12 = b[7], b22 = b[8];

  out[0] = a00 * b00;
  out[1] = a00 * b10 + a10 * b00;
  out[2] = a00 * b20 + a10 * b10 + a20 * b00;

  out[3] = a00 * b01 + a01 * b00;
  out[4] = a00 * b11 + a10 * b01 + a01 * b10 + a11 * b00;
  out[5] = a00 * b21 + a10 * b11 + a20 * b01 + a01 * b20 + a11 * b10 + a21 * b00;

  out[6] = a00 * b02 + a01 * b01 + a02 * b00;
  out[7] = a00 * b12 + a10 * b02 + a01 * b11 + a11 * b01 + a02 * b10 + a12 * b00;
  out[8] =
    a00 * b22 + a10 * b12 + a20 * b02 +
    a01 * b21 + a11 * b11 + a21 * b01 +
    a02 * b20 + a12 * b10 + a22 * b00;
  return out;
}

/**
 * Exact exp(a) for a bivariate Taylor jet a = a00 + delta (where delta has nilpotency order 5:
 * max degree in x is 2 and max degree in y is 2, so delta^5 === 0 identically!).
 */
export function jetExp(a) {
  const e0 = Math.exp(a[0]);
  const d = new Float64Array(9);
  for (let i = 1; i < 9; i++) d[i] = a[i];

  const d2 = jetMul(d, d);
  const d3 = jetMul(d2, d);
  const d4 = jetMul(d3, d);

  const out = new Float64Array(9);
  out[0] = e0;
  for (let i = 1; i < 9; i++) {
    out[i] = e0 * (d[i] + 0.5 * d2[i] + (1 / 6) * d3[i] + (1 / 24) * d4[i]);
  }
  return out;
}

/**
 * Evaluate polynomial p(z) = sum_k coeffs[k] z^k on a bivariate jet z using Horner's rule.
 */
export function jetPoly(coeffs, z) {
  const n = coeffs.length;
  if (n === 0) return new Float64Array(9);
  let acc = jetConst(coeffs[n - 1]);
  for (let k = n - 2; k >= 0; k--) {
    acc = jetMul(acc, z);
    acc[0] += coeffs[k];
  }
  return acc;
}

/**
 * Univariate polynomial derivative coefficients.
 */
export function polyDerivCoeffs(coeffs) {
  if (coeffs.length <= 1) return [0];
  const out = new Array(coeffs.length - 1);
  for (let k = 1; k < coeffs.length; k++) out[k - 1] = k * coeffs[k];
  return out;
}

/**
 * Convert Conrey/BCY odd-power representation:
 *   Q(x) = q0 + q1*(1-2x) + q3*(1-2x)^3 + q5*(1-2x)^5 + ...
 * into standard monomial coefficients in x.
 */
export function oddBasisQToMonomials(oddTerms) {
  // oddTerms: array of [power, coeff], e.g. [[0, 0.492], [1, 0.604], [3, -0.08], ...]
  let maxDeg = 0;
  for (const [p] of oddTerms) if (p > maxDeg) maxDeg = p;
  const coeffs = new Array(maxDeg + 1).fill(0);
  // Precompute powers of (1 - 2x)
  const pows = [[1]];
  for (let p = 1; p <= maxDeg; p++) {
    const prev = pows[p - 1];
    const next = new Array(p + 1).fill(0);
    for (let i = 0; i < prev.length; i++) {
      next[i] += prev[i];
      next[i + 1] -= 2 * prev[i];
    }
    pows.push(next);
  }
  for (const [p, c] of oddTerms) {
    for (let i = 0; i <= p; i++) coeffs[i] += c * pows[p][i];
  }
  return coeffs;
}

function evalPolyMonomial(coeffs, x) {
  let acc = 0;
  for (let k = coeffs.length - 1; k >= 0; k--) acc = acc * x + coeffs[k];
  return acc;
}

// ============================================================================
// EXACT BCY (2011) MAIN-TERM INTEGRALS: c_1, c_{12}, c_2
// ============================================================================

/**
 * Conrey (1989) / BCY (2011) Theorem 1:
 *   c_1 = Q(0)^2 + (1/theta_1) int_0^1 int_0^1 e^{2 R v} (Q(v) P_1'(u) + theta_1 (Q'(v) + R Q(v)) P_1(u))^2 du dv
 * Note: For standard normalization Q(0) = 1, Q(0)^2 = 1.
 */
export function computeC1(P1coeffs, Qcoeffs, R, theta1, nq = 20) {
  const { x: glx, w: glw } = gaussLegendre(nq);
  const P1p = polyDerivCoeffs(P1coeffs);
  const Qp = polyDerivCoeffs(Qcoeffs);
  const q0 = evalPolyMonomial(Qcoeffs, 0);

  // Separate u and v integrals cleanly!
  // Let A(u) = P1'(u), B(u) = theta1 * P1(u)
  // Let F(v) = Q(v),   G(v) = Q'(v) + R * Q(v)
  // Integral = I_AA * J_FF + 2 * I_AB * J_FG + I_BB * J_GG
  let iAA = 0, iAB = 0, iBB = 0;
  let jFF = 0, jFG = 0, jGG = 0;

  for (let i = 0; i < nq; i++) {
    const u = glx[i], wu = glw[i];
    const a = evalPolyMonomial(P1p, u);
    const b = theta1 * evalPolyMonomial(P1coeffs, u);
    iAA += wu * a * a;
    iAB += wu * a * b;
    iBB += wu * b * b;

    const v = glx[i], wv = glw[i];
    const ev = Math.exp(2 * R * v);
    const f = evalPolyMonomial(Qcoeffs, v);
    const g = evalPolyMonomial(Qp, v) + R * f;
    jFF += wv * ev * f * f;
    jFG += wv * ev * f * g;
    jGG += wv * ev * g * g;
  }

  return q0 * q0 + (iAA * jFF + 2 * iAB * jFG + iBB * jGG) / theta1;
}

/**
 * BCY (2011) Theorem 3.2 (eq:c12):
 *   c_{12} = 4 (theta_2^2 / theta_1^2) e^R d^2/(dx dy) [
 *     int_{0<=a+b<=1} int_0^1 u^2 (1-u) e^{R(theta_1(y-x) + u theta_2(a-b))}
 *     Q(-x theta_1 + a u theta_2) Q(1 + y theta_1 - b u theta_2)
 *     P_1(x + y + 1 - (1-u) theta_2 / theta_1) P_2''((1 - a - b) u) du da db
 *   ]_{x=y=0}
 *
 * Uses simplex map a = s*(1-w), b = s*w, Jacobian = s, 1 - a - b = 1 - s.
 * Exact derivative d^2/(dx dy)|_{0,0} = jet[4] (the x^1 y^1 coefficient).
 */
export function computeC12(P1coeffs, P2coeffs, Qcoeffs, R, theta1, theta2, nq = 14) {
  const { x: glx, w: glw } = gaussLegendre(nq);
  const P2pp = polyDerivCoeffs(polyDerivCoeffs(P2coeffs));
  const ratio = theta2 / theta1;
  const prefactor = 4 * ratio * ratio * Math.exp(R);

  let totalXY = 0;

  for (let iu = 0; iu < nq; iu++) {
    const u = glx[iu];
    const wu = glw[iu] * u * u * (1 - u);
    const p1Shift = 1 - (1 - u) * ratio;
    const zP1 = jetLinear(p1Shift, 1, 1);
    const jP1 = jetPoly(P1coeffs, zP1);

    for (let is = 0; is < nq; is++) {
      const s = glx[is];
      const ws = glw[is] * s;
      const p2val = evalPolyMonomial(P2pp, (1 - s) * u);
      if (p2val === 0) continue;

      const wus = wu * ws * p2val;
      for (let iw = 0; iw < nq; iw++) {
        const w = glx[iw];
        const a = s * (1 - w);
        const b = s * w;

        const zExp = jetLinear(R * u * theta2 * (a - b), -R * theta1, R * theta1);
        const jExp = jetExp(zExp);

        const zQ1 = jetLinear(a * u * theta2, -theta1, 0);
        const zQ2 = jetLinear(1 - b * u * theta2, 0, theta1);
        const jQ1 = jetPoly(Qcoeffs, zQ1);
        const jQ2 = jetPoly(Qcoeffs, zQ2);

        const prod = jetMul(jetMul(jExp, jQ1), jetMul(jQ2, jP1));
        totalXY += wus * glw[iw] * prod[4];
      }
    }
  }

  return prefactor * totalXY;
}

/**
 * BCY (2011) Theorem 3.3 (eq:c2):
 *   c_2 = (2/3) d^4/(dx^2 dy^2) [
 *     int_0^1^4 (1-r)^4 (1/theta_2 + D) e^{-theta_2 R D + 2 R t (1 + theta_2 D)}
 *     Q(theta_2(-y + u(x+r)) + t(1 + theta_2 D))
 *     Q(theta_2(-x + v(y+r)) + t(1 + theta_2 D))
 *     (x+r)(y+r) P_2''((1-u)(x+r)) P_2''((1-v)(y+r)) dt dr du dv
 *   ]_{x=y=0}
 * where D = x + y - v(y+r) - u(x+r) = -r(u+v) + (1-u)x + (1-v)y.
 * Exact derivative d^4/(dx^2 dy^2)|_{0,0} = 4 * jet[8] (since [x^2 y^2] * 2! * 2! = 4 * jet[8]).
 */
export function computeC2(P2coeffs, Qcoeffs, R, theta2, nq = 10) {
  const { x: glx, w: glw } = gaussLegendre(nq);
  const P2pp = polyDerivCoeffs(polyDerivCoeffs(P2coeffs));
  const invT2 = 1 / theta2;

  let totalX2Y2 = 0;

  for (let ir = 0; ir < nq; ir++) {
    const r = glx[ir];
    const wr = glw[ir] * Math.pow(1 - r, 4);

    // Precompute univariate x-only jets for each u (and identical y-only jets for v)
    const xFacs = new Array(nq);
    const yFacs = new Array(nq);
    for (let iu = 0; iu < nq; iu++) {
      const u = glx[iu];
      const zXr = jetLinear(r, 1, 0);
      const zYr = jetLinear(r, 0, 1);
      const zP2u = jetLinear((1 - u) * r, 1 - u, 0);
      const zP2v = jetLinear((1 - u) * r, 0, 1 - u);
      xFacs[iu] = jetMul(zXr, jetPoly(P2pp, zP2u));
      yFacs[iu] = jetMul(zYr, jetPoly(P2pp, zP2v));
    }

    for (let it = 0; it < nq; it++) {
      const t = glx[it];
      const wrt = wr * glw[it];
      const expSlope = R * (2 * t - 1) * theta2;
      const expConst = 2 * R * t;

      for (let iu = 0; iu < nq; iu++) {
        const u = glx[iu];
        const wru = wrt * glw[iu];
        const xFac = xFacs[iu];

        for (let iv = 0; iv < nq; iv++) {
          const v = glx[iv];
          // D = -r(u+v) + (1-u)x + (1-v)y
          const d00 = -r * (u + v);
          const d10 = 1 - u;
          const d01 = 1 - v;
          const jLin = jetLinear(invT2 + d00, d10, d01);

          // Exponent: 2 R t + R (2t - 1) theta_2 D
          const jExp = jetExp(jetLinear(expConst + expSlope * d00, expSlope * d10, expSlope * d01));

          // Arg Q1 = t + theta_2 * (t*D - y + u*(x+r))
          //        = t + theta_2 * (t*d00 + u*r + (t*d10 + u)*x + (t*d01 - 1)*y)
          const zQ1 = jetLinear(
            t + theta2 * (t * d00 + u * r),
            theta2 * (t * d10 + u),
            theta2 * (t * d01 - 1)
          );
          // Arg Q2 = t + theta_2 * (t*D - x + v*(y+r))
          const zQ2 = jetLinear(
            t + theta2 * (t * d00 + v * r),
            theta2 * (t * d10 - 1),
            theta2 * (t * d01 + v)
          );

          const jKernel = jetMul(jetMul(jLin, jExp), jetMul(jetPoly(Qcoeffs, zQ1), jetPoly(Qcoeffs, zQ2)));
          const jFull = jetMul(jKernel, jetMul(xFac, yFacs[iv]));
          totalX2Y2 += wru * glw[iv] * jFull[8];
        }
      }
    }
  }

  // (2/3) * (2! * 2!) = 8/3
  return (8 / 3) * totalX2Y2;
}

/**
 * Evaluate full BCY (2011) functional c = c_1 + 2 c_{12} + c_2 and Levinson bound kappa = 1 - log(c)/R.
 */
export function evaluateBCYFunctional(P1coeffs, P2coeffs, Qcoeffs, R, theta1, theta2, opts = {}) {
  const nq1 = opts.nq1 ?? 20;
  const nq12 = opts.nq12 ?? 14;
  const nq2 = opts.nq2 ?? 10;
  const c1 = computeC1(P1coeffs, Qcoeffs, R, theta1, nq1);
  const c12 = computeC12(P1coeffs, P2coeffs, Qcoeffs, R, theta1, theta2, nq12);
  const c2 = computeC2(P2coeffs, Qcoeffs, R, theta2, nq2);
  const c = c1 + 2 * c12 + c2;
  const kappa = 1 - Math.log(c) / R;
  return { c, c1, c12, c2, kappa };
}

// ============================================================================
// EXACT COUPLED QUADRATIC VARIATIONAL SOLVER FOR (P_1, P_2)
// ============================================================================

/**
 * Basis for P_1(x) satisfying P_1(0) = 0, P_1(1) = 1:
 *   P_1(x) = x + sum_{m=1}^{degP1-1} a_m * (x^{m+1} - x)
 * Basis for P_2(x) satisfying P_2(0) = P_2'(0) = P_2''(0) = 0:
 *   P_2(x) = sum_{j=0}^{numP2-1} b_j * x^{j+3}
 *
 * Since c(a, b) = c0 + 2 g^T z + z^T H z is an EXACT quadratic form in z = [a, b],
 * we assemble the exact symmetric Hessian H and linear vector g directly from
 * Gauss-Legendre inner products (with zero finite differences!) and solve H z* = -g!
 */
export function buildBCYQuadraticSystem(Qcoeffs, R, theta1, theta2, degP1 = 5, numP2 = 3, opts = {}) {
  const nq1 = opts.nq1 ?? 20;
  const nq12 = opts.nq12 ?? 12;
  const nq2 = opts.nq2 ?? 9;

  const n1 = Math.max(0, degP1 - 1); // free coords for P1
  const n2 = Math.max(0, numP2);     // free coords for P2 (degrees 3 .. 2+numP2)
  const dim = n1 + n2;

  // Build monomial vectors for P1 base (x) and P1 free basis (x^{m+1} - x)
  const p1Base = new Array(degP1 + 1).fill(0);
  p1Base[1] = 1;
  const p1Basis = [];
  for (let m = 1; m <= n1; m++) {
    const v = new Array(degP1 + 1).fill(0);
    v[1] = -1;
    v[m + 1] = 1;
    p1Basis.push(v);
  }
  const p2Basis = [];
  for (let j = 0; j < n2; j++) {
    const v = new Array(j + 4).fill(0);
    v[j + 3] = 1;
    p2Basis.push(v);
  }

  const H = Array.from({ length: dim }, () => new Float64Array(dim));
  const g = new Float64Array(dim);

  // --- BLOCK 1: c_1(P1, P1) ---
  const { x: glx1, w: glw1 } = gaussLegendre(nq1);
  const Qp = polyDerivCoeffs(Qcoeffs);
  const q0 = evalPolyMonomial(Qcoeffs, 0);
  let jFF = 0, jFG = 0, jGG = 0;
  for (let i = 0; i < nq1; i++) {
    const v = glx1[i], wv = glw1[i];
    const ev = Math.exp(2 * R * v);
    const f = evalPolyMonomial(Qcoeffs, v);
    const gv = evalPolyMonomial(Qp, v) + R * f;
    jFF += wv * ev * f * f;
    jFG += wv * ev * f * gv;
    jGG += wv * ev * gv * gv;
  }

  function c1Bilinear(pa, pb) {
    const pap = polyDerivCoeffs(pa);
    const pbp = polyDerivCoeffs(pb);
    let iAA = 0, iAB = 0, iBA = 0, iBB = 0;
    for (let i = 0; i < nq1; i++) {
      const u = glx1[i], wu = glw1[i];
      const aa = evalPolyMonomial(pap, u);
      const ab = theta1 * evalPolyMonomial(pa, u);
      const ba = evalPolyMonomial(pbp, u);
      const bb = theta1 * evalPolyMonomial(pb, u);
      iAA += wu * aa * ba;
      iAB += wu * aa * bb;
      iBA += wu * ab * ba;
      iBB += wu * ab * bb;
    }
    return (iAA * jFF + (iAB + iBA) * jFG + iBB * jGG) / theta1;
  }

  const c0 = q0 * q0 + c1Bilinear(p1Base, p1Base);
  for (let i = 0; i < n1; i++) {
    g[i] = c1Bilinear(p1Base, p1Basis[i]);
    for (let j = i; j < n1; j++) {
      const val = c1Bilinear(p1Basis[i], p1Basis[j]);
      H[i][j] = val;
      H[j][i] = val;
    }
  }

  // --- BLOCK 12: 2 * c_{12}(P1, P2) (shared kernel across all basis pairs!) ---
  if (n2 > 0) {
    const { x: glx12, w: glw12 } = gaussLegendre(nq12);
    const ratio = theta2 / theta1;
    const pre12 = 4 * ratio * ratio * Math.exp(R);
    const p2ppBasis = p2Basis.map((b) => polyDerivCoeffs(polyDerivCoeffs(b)));

    for (let iu = 0; iu < nq12; iu++) {
      const u = glx12[iu];
      const wu = glw12[iu] * u * u * (1 - u);
      const zP1 = jetLinear(1 - (1 - u) * ratio, 1, 1);
      const jP1Base = jetPoly(p1Base, zP1);
      const jP1List = p1Basis.map((b) => jetPoly(b, zP1));

      for (let is = 0; is < nq12; is++) {
        const s = glx12[is];
        const ws = glw12[is] * s;
        const p2Vals = p2ppBasis.map((pp) => evalPolyMonomial(pp, (1 - s) * u));

        // Accumulate kernel jet over w
        const kSum = new Float64Array(9);
        for (let iw = 0; iw < nq12; iw++) {
          const w = glx12[iw];
          const a = s * (1 - w);
          const b = s * w;
          const jExp = jetExp(jetLinear(R * u * theta2 * (a - b), -R * theta1, R * theta1));
          const jQ1 = jetPoly(Qcoeffs, jetLinear(a * u * theta2, -theta1, 0));
          const jQ2 = jetPoly(Qcoeffs, jetLinear(1 - b * u * theta2, 0, theta1));
          const k = jetMul(jExp, jetMul(jQ1, jQ2));
          const ww = glw12[iw];
          for (let q = 0; q < 9; q++) kSum[q] += ww * k[q];
        }

        const wus = pre12 * wu * ws;
        const baseXY = jetMul(kSum, jP1Base)[4];
        for (let j = 0; j < n2; j++) {
          // Contributes 2 * c12(p1Base, p2_j) => linear term g[n1 + j] gets + c12(p1Base, p2_j)
          g[n1 + j] += wus * p2Vals[j] * baseXY;
        }
        for (let i = 0; i < n1; i++) {
          const biXY = jetMul(kSum, jP1List[i])[4];
          for (let j = 0; j < n2; j++) {
            // 2 * c12(a_i p1_i, b_j p2_j) => off-diagonal H[i][n1+j] gets + c12(p1_i, p2_j)
            const val = wus * p2Vals[j] * biXY;
            H[i][n1 + j] += val;
            H[n1 + j][i] += val;
          }
        }
      }
    }

    // --- BLOCK 2: c_2(P2, P2) (shared kernel across all basis pairs!) ---
    const { x: glx2, w: glw2 } = gaussLegendre(nq2);
    const invT2 = 1 / theta2;
    const pre2 = 8 / 3;

    for (let ir = 0; ir < nq2; ir++) {
      const r = glx2[ir];
      const wr = glw2[ir] * Math.pow(1 - r, 4);

      // Precompute x-factors (for u) and y-factors (for v) for each basis function of P2
      const xFac = Array.from({ length: n2 }, () => new Array(nq2));
      const yFac = Array.from({ length: n2 }, () => new Array(nq2));
      for (let j = 0; j < n2; j++) {
        for (let iu = 0; iu < nq2; iu++) {
          const u = glx2[iu];
          const zXr = jetLinear(r, 1, 0);
          const zYr = jetLinear(r, 0, 1);
          xFac[j][iu] = jetMul(zXr, jetPoly(p2ppBasis[j], jetLinear((1 - u) * r, 1 - u, 0)));
          yFac[j][iu] = jetMul(zYr, jetPoly(p2ppBasis[j], jetLinear((1 - u) * r, 0, 1 - u)));
        }
      }

      // Accumulate kernel integrated over t for each (u, v) pair!
      for (let iu = 0; iu < nq2; iu++) {
        const u = glx2[iu];
        const wru = pre2 * wr * glw2[iu];
        for (let iv = 0; iv < nq2; iv++) {
          const v = glx2[iv];
          const wruv = wru * glw2[iv];
          const d00 = -r * (u + v);
          const d10 = 1 - u;
          const d01 = 1 - v;
          const jLin = jetLinear(invT2 + d00, d10, d01);

          const kSum = new Float64Array(9);
          for (let it = 0; it < nq2; it++) {
            const t = glx2[it];
            const wt = glw2[it];
            const expSlope = R * (2 * t - 1) * theta2;
            const jExp = jetExp(jetLinear(2 * R * t + expSlope * d00, expSlope * d10, expSlope * d01));
            const zQ1 = jetLinear(t + theta2 * (t * d00 + u * r), theta2 * (t * d10 + u), theta2 * (t * d01 - 1));
            const zQ2 = jetLinear(t + theta2 * (t * d00 + v * r), theta2 * (t * d10 - 1), theta2 * (t * d01 + v));
            const k = jetMul(jetMul(jLin, jExp), jetMul(jetPoly(Qcoeffs, zQ1), jetPoly(Qcoeffs, zQ2)));
            for (let q = 0; q < 9; q++) kSum[q] += wt * k[q];
          }

          for (let j = 0; j < n2; j++) {
            const kx = jetMul(kSum, xFac[j][iu]);
            for (let k = j; k < n2; k++) {
              // Symmetric bilinear value: [x^2 y^2] of (kSum * xFac_j(u) * yFac_k(v))
              const val = wruv * jetMul(kx, yFac[k][iv])[8];
              H[n1 + j][n1 + k] += val;
            }
          }
        }
      }
    }

    // Mirror upper triangle of Block 2 (already symmetric over full (u, v) sum)
    for (let j = 0; j < n2; j++) {
      for (let k = j + 1; k < n2; k++) {
        H[n1 + k][n1 + j] = H[n1 + j][n1 + k];
      }
    }
  }

  return { H, g, c0, n1, n2, dim, p1Base, p1Basis, p2Basis };
}

/**
 * Solve the exact coupled (P_1, P_2) variational minimum H z* = -g for fixed (Q, R, theta1, theta2).
 */
export function solveOptimalBCY(Qcoeffs, R, theta1, theta2, degP1 = 5, numP2 = 3, opts = {}) {
  const sys = buildBCYQuadraticSystem(Qcoeffs, R, theta1, theta2, degP1, numP2, opts);
  const { H, g, c0, n1, n2, dim, p1Base, p1Basis, p2Basis } = sys;

  const rhs = new Float64Array(dim);
  for (let i = 0; i < dim; i++) rhs[i] = -g[i];
  const zStar = dim > 0 ? solveLinear(H, rhs) : new Float64Array(0);

  // Stationarity residual ||H z* + g||_inf
  let stationarityResidual = 0;
  let quadVal = c0;
  for (let i = 0; i < dim; i++) {
    let hzi = 0;
    for (let j = 0; j < dim; j++) hzi += H[i][j] * zStar[j];
    stationarityResidual = Math.max(stationarityResidual, Math.abs(hzi + g[i]));
    quadVal += 2 * g[i] * zStar[i] + zStar[i] * hzi;
  }

  // Reconstruct optimal P1 and P2 monomial coefficients
  const P1 = p1Base.slice();
  for (let i = 0; i < n1; i++) {
    for (let k = 0; k < P1.length; k++) P1[k] += zStar[i] * p1Basis[i][k];
  }
  const P2 = new Array(n2 + 3).fill(0);
  for (let j = 0; j < n2; j++) {
    for (let k = 0; k < p2Basis[j].length; k++) P2[k] += zStar[n1 + j] * p2Basis[j][k];
  }

  const eigs = dim > 0 ? jacobiSymmetricEigenvalues(H) : [1];
  const minEig = eigs[0];
  const maxEig = eigs[eigs.length - 1];
  const conditionNumber = minEig > 0 ? maxEig / minEig : Infinity;
  const kappa = 1 - Math.log(quadVal) / R;

  return {
    c: quadVal,
    kappa,
    P1,
    P2,
    zStar: Array.from(zStar),
    dim,
    minEig,
    maxEig,
    conditionNumber,
    isPositiveDefinite: minEig > 0,
    stationarityResidual
  };
}
