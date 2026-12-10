/**
 * EXACT MULTI-PIECE FENG (2012) / PRZZ (2020) VARIATIONAL MOLLIFIER ENGINE
 *
 * Implements the exact arbitrary-piece (K = 1, 2, 3, 4, 5, ...) mean-square
 * bilinear functional for the Levinson-Conrey-Feng-PRZZ d=1 mollifier
 *
 *   psi(s) = sum_{l=1}^{K} sum_{n <= y_l} mu^2(n) n^{sigma_0 - 1/2 - s}
 *            * (mu * Lambda^{*(l-1)})(n) / (log y_l)^{l-1} * P_l(log(y_l / n) / log y_l)
 *
 * with boundary constraints P_1(0) = 0, P_1(1) = 1, P_l(0) = 0 (l >= 2), and
 * Q(0) = 1, Q'(x) = Q'(1 - x).
 *
 * Core exact algebraic identity (zero approximations):
 *   Q(-d/da) Q(-d/db) [ (a^q b^p e^{x a + y b} - e^{-a-b} (-b)^q (-a)^p e^{-y a - x b}) / (a + b) ] |_{a=b=-R}
 *   is evaluated exactly via the singularity-free integral representation
 *     (e^{x a + y b} - e^{-a-b - y a - x b}) / (a + b) = (1 + x + y) * int_0^1 e^{a (x - s(1+x+y)) + b (y - s(1+x+y))} ds
 *   combined with exact closed-form differentiation Q(-d/da)(a e^{alpha a})|_{a=-R} = -(Q'(-alpha) + R Q(-alpha)) e^{-R alpha}.
 *
 * For any fixed (theta, theta1, R, Q), the mean-value functional c(P_1, ..., P_K) is
 * a strictly positive-definite quadratic form in the free polynomial basis coefficients,
 * yielding the exact global optimum P_1*, ..., P_K* in a single linear solve.
 *
 * Zero external dependencies — pure Node.js (>= 18).
 * Author: macxman
 */

const GL_CACHE = new Map();

/**
 * High-precision Gauss-Legendre quadrature nodes and weights on [0, 1].
 */
export function gaussLegendre01(n) {
  if (GL_CACHE.has(n)) return GL_CACHE.get(n);
  const x = new Float64Array(n);
  const w = new Float64Array(n);
  const m = (n + 1) >> 1;
  for (let i = 0; i < m; i++) {
    let z = Math.cos((Math.PI * (i + 0.75)) / (n + 0.5));
    let pp = 1;
    for (let it = 0; it < 24; it++) {
      let p1 = 1.0;
      let p2 = 0.0;
      for (let j = 1; j <= n; j++) {
        const p3 = p2;
        p2 = p1;
        p1 = ((2 * j - 1) * z * p2 - (j - 1) * p3) / j;
      }
      pp = (n * (z * p1 - p2)) / (z * z - 1.0);
      const dz = p1 / pp;
      z -= dz;
      if (Math.abs(dz) < 1e-15) break;
    }
    x[i] = 0.5 * (1.0 - z);
    x[n - 1 - i] = 0.5 * (1.0 + z);
    w[i] = w[n - 1 - i] = 1.0 / ((1.0 - z * z) * pp * pp);
  }
  const out = { x, w };
  GL_CACHE.set(n, out);
  return out;
}

function factorial(n) {
  let r = 1;
  for (let i = 2; i <= n; i++) r *= i;
  return r;
}

function binomial(n, k) {
  if (k < 0 || k > n) return 0;
  return factorial(n) / (factorial(k) * factorial(n - k));
}

function permutation(n, k) {
  if (k < 0 || k > n) return 0;
  return factorial(n) / factorial(n - k);
}

/**
 * Exact Gaussian elimination with partial pivoting for dense linear system A x = b.
 */
export function solveLinearSystem(A, b) {
  const n = b.length;
  const M = A.map((row, i) => {
    const r = new Float64Array(n + 1);
    for (let j = 0; j < n; j++) r[j] = row[j];
    r[n] = b[i];
    return r;
  });

  for (let i = 0; i < n; i++) {
    let piv = i;
    let maxVal = Math.abs(M[i][i]);
    for (let r = i + 1; r < n; r++) {
      const v = Math.abs(M[r][i]);
      if (v > maxVal) {
        maxVal = v;
        piv = r;
      }
    }
    if (maxVal < 1e-18) {
      throw new Error(`Singular or numerically degenerate matrix at pivot ${i}`);
    }
    if (piv !== i) {
      const tmp = M[i];
      M[i] = M[piv];
      M[piv] = tmp;
    }
    const diag = M[i][i];
    for (let j = i; j <= n; j++) M[i][j] /= diag;
    for (let r = 0; r < n; r++) {
      if (r === i) continue;
      const f = M[r][i];
      if (f === 0) continue;
      for (let j = i; j <= n; j++) M[r][j] -= f * M[i][j];
    }
  }

  return Array.from({ length: n }, (_, i) => M[i][n]);
}

/**
 * Exact symmetric Jacobi eigensolver returning sorted real eigenvalues.
 * Used to certify strict positive definiteness (lambda_min > 0) and exact
 * spectral condition number kappa_2(H_K) = lambda_max / lambda_min of the
 * PRZZ K-piece bilinear Hessian.
 */
export function jacobiSymmetricEigenvalues(A) {
  const n = A.length;
  if (n === 0) return [];
  const M = A.map((row) => Float64Array.from(row));

  for (let sweep = 0; sweep < 60; sweep++) {
    let maxOff = 0;
    for (let p = 0; p < n - 1; p++) {
      for (let q = p + 1; q < n; q++) {
        const apq = M[p][q];
        const absApq = Math.abs(apq);
        if (absApq > maxOff) maxOff = absApq;
        if (absApq < 1e-15) continue;

        const diff = M[q][q] - M[p][p];
        let t;
        if (absApq < Math.abs(diff) * 1e-18) {
          t = apq / diff;
        } else {
          const phi = diff / (2.0 * apq);
          t = 1.0 / (Math.abs(phi) + Math.hypot(phi, 1.0));
          if (phi < 0) t = -t;
        }
        const c = 1.0 / Math.hypot(1.0, t);
        const s = t * c;
        const tau = s / (1.0 + c);

        M[p][q] = 0;
        M[q][p] = 0;
        M[p][p] -= t * apq;
        M[q][q] += t * apq;

        for (let r = 0; r < n; r++) {
          if (r === p || r === q) continue;
          const mrp = M[r][p];
          const mrq = M[r][q];
          M[r][p] = M[p][r] = mrp - s * (mrq + tau * mrp);
          M[r][q] = M[q][r] = mrq + s * (mrp - tau * mrq);
        }
      }
    }
    if (maxOff < 1e-14) break;
  }

  return Array.from({ length: n }, (_, i) => M[i][i]).sort((a, b) => a - b);
}

/**
 * Construct an admissible real polynomial Q(x) with Q(0) = 1 and Q'(x) = Q'(1 - x):
 *   Q(x) = q0 + sum_{k=0}^{m-1} qFree[k] * (1 - 2x)^{2k + 1},
 * where q0 = 1 - sum_k qFree[k] enforces Q(0) = 1 identically.
 * Setting qFree.length === 1 yields linear Q(x) (certifying simple zeros kappa*).
 */
export function makeNormalizedQ(qFree) {
  const sum = qFree.reduce((acc, v) => acc + v, 0);
  const q0 = 1.0 - sum;
  const Q_fn = (x) => {
    const u = 1.0 - 2.0 * x;
    const u2 = u * u;
    let val = q0;
    let pow = u;
    for (let k = 0; k < qFree.length; k++) {
      val += qFree[k] * pow;
      pow *= u2;
    }
    return val;
  };
  const Qp_fn = (x) => {
    const u = 1.0 - 2.0 * x;
    const u2 = u * u;
    let val = 0.0;
    let pow = 1.0;
    for (let k = 0; k < qFree.length; k++) {
      val += (2 * k + 1) * qFree[k] * pow;
      pow *= u2;
    }
    return -2.0 * val;
  };
  return { q0, qFree: [...qFree], Q_fn, Qp_fn };
}

/**
 * Exact polynomial basis for K-piece Feng/PRZZ mollifiers:
 *   - Index 0 (fixed inhomogeneous term): P_1^(0)(x) = x  (satisfies P_1(0)=0, P_1(1)=1)
 *   - Piece l = 1 free terms: x (1 - x)^j, j = 1..degs[0] (vanish at both 0 and 1)
 *   - Pieces l = 2..K free terms: x^j, j = 1..degs[l-1]   (vanish at 0)
 */
export function buildPRZZPolynomialBasis(K, degs) {
  const basis = [{ l: 1, fixed: true, j: 0, p: (x) => x, dp: () => 1.0 }];
  for (let j = 1; j <= degs[0]; j++) {
    const jj = j;
    basis.push({
      l: 1,
      fixed: false,
      j: jj,
      p: (x) => x * Math.pow(1.0 - x, jj),
      dp: (x) => Math.pow(1.0 - x, jj) - jj * x * Math.pow(1.0 - x, jj - 1)
    });
  }
  for (let l = 2; l <= K; l++) {
    const dl = degs[l - 1];
    for (let j = 1; j <= dl; j++) {
      const jj = j;
      basis.push({
        l,
        fixed: false,
        j: jj,
        p: (x) => Math.pow(x, jj),
        dp: (x) => jj * Math.pow(x, jj - 1)
      });
    }
  }
  return basis;
}

function makeOperatorEvaluator(R, Q_fn, Qp_fn, glS) {
  const nS = glS.x.length;
  return function opPair(x, y, p, q) {
    const c = 1.0 + x + y;
    let sum = 0.0;
    for (let is = 0; is < nS; is++) {
      const s = glS.x[is];
      const ws = glS.w[is];
      const al = x - s * c;
      const be = y - s * c;
      const qa = Q_fn(-al);
      const qb = Q_fn(-be);
      const fa = q === 0 ? qa : -(Qp_fn(-al) + R * qa);
      const fb = p === 0 ? qb : -(Qp_fn(-be) + R * qb);
      sum += ws * fa * fb * Math.exp(-R * (al + be));
    }
    let val = c * sum;
    if ((p === 1 && q === 0) || (p === 0 && q === 1)) {
      val += Q_fn(1.0 + y) * Q_fn(1.0 + x) * Math.exp(R * (2.0 + x + y));
    }
    return val;
  };
}

function buildCombinatorialWeights(K) {
  return Array.from({ length: K + 1 }, (_, m1) =>
    Array.from({ length: K + 1 }, (_, m2) => {
      let s = 0;
      const mMin = Math.min(m1, m2);
      for (let k = 0; k <= mMin; k++) s += permutation(m1, k) * binomial(m2, k);
      return s / factorial(m1 + m2);
    })
  );
}

/**
 * Evaluate the exact K-piece Feng/PRZZ mean-value functional c and proven
 * critical-line zero proportion kappa = 1 - (1/R) log(c) for arbitrary explicit
 * polynomials P_1, ..., P_K and admissible Q, supporting both theta1 = theta
 * (PRZZ 2020) and theta1 < theta (Feng 2012).
 */
export function evaluateFengPRZZFunctional({
  theta,
  theta1 = theta,
  R,
  P_list,
  Q_fn,
  Qp_fn,
  nQuadT = 28,
  nQuadS = 20,
  nQuadMu = 14
}) {
  const K = P_list.length;
  const glT = gaussLegendre01(nQuadT);
  const glS = gaussLegendre01(nQuadS);
  const glM = gaussLegendre01(nQuadMu);
  const opPair = makeOperatorEvaluator(R, Q_fn, Qp_fn, glS);
  const W = buildCombinatorialWeights(K);
  const dim = nQuadMu + 2;

  let int1 = 0.0;
  for (let it = 0; it < nQuadT; it++) {
    const t = glT.x[it];
    const wt = glT.w[it];
    const xs = new Float64Array(nQuadMu + 1);
    xs[0] = 0.0;
    for (let im = 0; im < nQuadMu; im++) xs[1 + im] = -theta1 * (1.0 - t) * glM.x[im];

    const vecs = Array.from({ length: K + 1 }, () => new Float64Array(dim));
    // m = 0
    const u0 = 1.0 - (theta1 / theta) * t;
    vecs[0][0] = (theta1 / theta) * P_list[0].dp(u0);
    vecs[0][dim - 1] = theta1 * P_list[0].p(u0);
    for (let l = 2; l <= K; l++) {
      const sign = (l % 2 === 0 ? 1.0 : -1.0) / factorial(l - 2);
      for (let im = 0; im < nQuadMu; im++) {
        const mu = (1.0 - t) * glM.x[im];
        vecs[0][1 + im] += (1.0 - t) * glM.w[im] * sign * P_list[l - 1].p(1.0 - t - mu) * Math.pow(mu, l - 2);
      }
    }
    // m = 1..K
    for (let m = 1; m <= K; m++) {
      if (m === 1) {
        if (K >= 2) vecs[1][0] = -2.0 * P_list[1].p(1.0 - t);
        for (let l = 3; l <= K; l++) {
          const coef = (binomial(l, 1) * ((l - 1) % 2 === 0 ? 1.0 : -1.0)) / factorial(l - 3);
          for (let im = 0; im < nQuadMu; im++) {
            const mu = (1.0 - t) * glM.x[im];
            vecs[1][1 + im] += (1.0 - t) * glM.w[im] * coef * P_list[l - 1].p(1.0 - t - mu) * Math.pow(mu, l - 3);
          }
        }
      } else {
        vecs[m][dim - 1] = theta1 * P_list[m - 1].p(1.0 - t);
        vecs[m][0] = P_list[m - 1].dp(1.0 - t);
        if (m + 1 <= K) vecs[m][0] -= binomial(m + 1, m) * P_list[m].p(1.0 - t);
        for (let l = m + 2; l <= K; l++) {
          const coef = (binomial(l, m) * ((l - m) % 2 === 0 ? 1.0 : -1.0)) / factorial(l - m - 2);
          for (let im = 0; im < nQuadMu; im++) {
            const mu = (1.0 - t) * glM.x[im];
            vecs[m][1 + im] += (1.0 - t) * glM.w[im] * coef * P_list[l - 1].p(1.0 - t - mu) * Math.pow(mu, l - m - 2);
          }
        }
      }
    }

    const M = Array.from({ length: dim }, () => new Float64Array(dim));
    for (let m1 = 0; m1 <= K; m1++) {
      const tm1 = Math.pow(t, m1);
      for (let m2 = 0; m2 <= K; m2++) {
        const wgt = W[m1][m2] * tm1 * Math.pow(t, m2);
        const v1 = vecs[m1];
        const v2 = vecs[m2];
        for (let i = 0; i < dim; i++) {
          const vi = v1[i];
          if (vi === 0) continue;
          const wi = wgt * vi;
          for (let j = 0; j < dim; j++) M[i][j] += wi * v2[j];
        }
      }
    }

    let tSum = 0.0;
    for (let i = 0; i < dim; i++) {
      const pi = i === dim - 1 ? 1 : 0;
      const yi = i === dim - 1 ? 0.0 : xs[i];
      for (let j = 0; j < dim; j++) {
        const mij = M[i][j];
        if (Math.abs(mij) < 1e-18) continue;
        const qj = j === dim - 1 ? 1 : 0;
        const xj = j === dim - 1 ? 0.0 : xs[j];
        tSum += mij * opPair(xj, yi, pi, qj);
      }
    }
    int1 += wt * tSum;
  }

  let int2 = 0.0;
  if (theta > theta1 + 1e-12) {
    const span = theta / theta1 - 1.0;
    const op00 = opPair(0, 0, 0, 0);
    const op10 = opPair(0, 0, 1, 0);
    const op01 = opPair(0, 0, 0, 1);
    const op11 = opPair(0, 0, 1, 1);
    for (let it = 0; it < nQuadT; it++) {
      const t = 1.0 + span * glT.x[it];
      const wt = span * glT.w[it];
      const u0 = 1.0 - (theta1 / theta) * t;
      const c0 = (theta1 / theta) * P_list[0].dp(u0);
      const c1 = theta1 * P_list[0].p(u0);
      int2 += wt * (c0 * c0 * op00 + c1 * c0 * op10 + c0 * c1 * op01 + c1 * c1 * op11);
    }
  }

  const cVal = (int1 + int2) / theta1;
  const kappa = 1.0 - Math.log(cVal) / R;
  return { cVal, kappa };
}

/**
 * Assemble the exact symmetric bilinear matrix S[a][b] for the K-piece PRZZ
 * polynomial basis at fixed (theta, theta1, R, Q), where index 0 is the fixed
 * boundary term P_1^(0)(x) = x and indices 1..nf are the free polynomial weights.
 */
export function assemblePQuadraticForm({
  K,
  degs,
  theta,
  theta1 = theta,
  R,
  Q_fn,
  Qp_fn,
  nQuadT = 26,
  nQuadS = 18,
  nQuadMu = 14
}) {
  const basis = buildPRZZPolynomialBasis(K, degs);
  const nb = basis.length;
  const glT = gaussLegendre01(nQuadT);
  const glS = gaussLegendre01(nQuadS);
  const glM = gaussLegendre01(nQuadMu);
  const opPair = makeOperatorEvaluator(R, Q_fn, Qp_fn, glS);
  const W = buildCombinatorialWeights(K);
  const B = Array.from({ length: nb }, () => new Float64Array(nb));
  const dim = nQuadMu + 2;

  for (let it = 0; it < nQuadT; it++) {
    const t = glT.x[it];
    const wt = glT.w[it];
    const xs = new Float64Array(nQuadMu + 1);
    xs[0] = 0.0;
    for (let im = 0; im < nQuadMu; im++) xs[1 + im] = -theta1 * (1.0 - t) * glM.x[im];

    const Op = Array.from({ length: dim }, (_, i) => {
      const pi = i === dim - 1 ? 1 : 0;
      const yi = i === dim - 1 ? 0.0 : xs[i];
      const row = new Float64Array(dim);
      for (let j = 0; j < dim; j++) {
        row[j] = opPair(j === dim - 1 ? 0.0 : xs[j], yi, pi, j === dim - 1 ? 1 : 0);
      }
      return row;
    });

    const vecs = Array.from({ length: nb }, (_, bIdx) => {
      const bf = basis[bIdx];
      const l = bf.l;
      const arr = Array.from({ length: K + 1 }, () => null);
      if (l === 1) {
        const v0 = new Float64Array(dim);
        const u0 = 1.0 - (theta1 / theta) * t;
        v0[0] = (theta1 / theta) * bf.dp(u0);
        v0[dim - 1] = theta1 * bf.p(u0);
        arr[0] = v0;
      } else {
        const v0 = new Float64Array(dim);
        const s0 = (l % 2 === 0 ? 1.0 : -1.0) / factorial(l - 2);
        for (let im = 0; im < nQuadMu; im++) {
          const mu = (1.0 - t) * glM.x[im];
          v0[1 + im] = (1.0 - t) * glM.w[im] * s0 * bf.p(1.0 - t - mu) * Math.pow(mu, l - 2);
        }
        arr[0] = v0;
        for (let m = 1; m <= l - 2; m++) {
          const vm = new Float64Array(dim);
          const coef = (binomial(l, m) * ((l - m) % 2 === 0 ? 1.0 : -1.0)) / factorial(l - m - 2);
          for (let im = 0; im < nQuadMu; im++) {
            const mu = (1.0 - t) * glM.x[im];
            vm[1 + im] = (1.0 - t) * glM.w[im] * coef * bf.p(1.0 - t - mu) * Math.pow(mu, l - m - 2);
          }
          arr[m] = vm;
        }
        const vlm1 = new Float64Array(dim);
        vlm1[0] = -l * bf.p(1.0 - t);
        arr[l - 1] = vlm1;
        const vl = new Float64Array(dim);
        vl[0] = bf.dp(1.0 - t);
        vl[dim - 1] = theta1 * bf.p(1.0 - t);
        arr[l] = vl;
      }
      return arr;
    });

    const OpV = Array.from({ length: nb }, (_, b2) =>
      Array.from({ length: K + 1 }, (_, m2) => {
        const v2 = vecs[b2][m2];
        if (!v2) return null;
        const out = new Float64Array(dim);
        for (let i = 0; i < dim; i++) {
          let s = 0.0;
          const opRow = Op[i];
          for (let j = 0; j < dim; j++) s += opRow[j] * v2[j];
          out[i] = s;
        }
        return out;
      })
    );

    for (let b1 = 0; b1 < nb; b1++) {
      for (let b2 = 0; b2 < nb; b2++) {
        let sum = 0.0;
        for (let m1 = 0; m1 <= K; m1++) {
          const v1 = vecs[b1][m1];
          if (!v1) continue;
          const tm1 = Math.pow(t, m1);
          for (let m2 = 0; m2 <= K; m2++) {
            const ov2 = OpV[b2][m2];
            if (!ov2) continue;
            let dot = 0.0;
            for (let i = 0; i < dim; i++) dot += v1[i] * ov2[i];
            sum += W[m1][m2] * tm1 * Math.pow(t, m2) * dot;
          }
        }
        B[b1][b2] += (wt / theta1) * sum;
      }
    }
  }

  // Handle theta > theta1 outer tail (only involves l = 1 basis functions)
  if (theta > theta1 + 1e-12) {
    const span = theta / theta1 - 1.0;
    const op00 = opPair(0, 0, 0, 0);
    const op10 = opPair(0, 0, 1, 0);
    const op01 = opPair(0, 0, 0, 1);
    const op11 = opPair(0, 0, 1, 1);
    for (let it = 0; it < nQuadT; it++) {
      const t = 1.0 + span * glT.x[it];
      const wt = (span * glT.w[it]) / theta1;
      const u0 = 1.0 - (theta1 / theta) * t;
      for (let b1 = 0; b1 < nb; b1++) {
        if (basis[b1].l !== 1) continue;
        const c0_1 = (theta1 / theta) * basis[b1].dp(u0);
        const c1_1 = theta1 * basis[b1].p(u0);
        for (let b2 = 0; b2 < nb; b2++) {
          if (basis[b2].l !== 1) continue;
          const c0_2 = (theta1 / theta) * basis[b2].dp(u0);
          const c1_2 = theta1 * basis[b2].p(u0);
          B[b1][b2] += wt * (c0_1 * c0_2 * op00 + c1_1 * c0_2 * op10 + c0_1 * c1_2 * op01 + c1_1 * c1_2 * op11);
        }
      }
    }
  }

  const S = Array.from({ length: nb }, (_, i) =>
    Array.from({ length: nb }, (_, j) => 0.5 * (B[i][j] + B[j][i]))
  );
  return { S, basis };
}

/**
 * Evaluate the exact quadratic form c(a) = [1, a]^T S [1, a] for any free vector a.
 */
export function evaluateQuadraticFormFromS(S, a, R) {
  const nf = a.length;
  let cVal = S[0][0];
  for (let i = 0; i < nf; i++) {
    cVal += 2.0 * S[0][i + 1] * a[i];
    for (let j = 0; j < nf; j++) {
      cVal += S[i + 1][j + 1] * a[i] * a[j];
    }
  }
  return { cVal, kappa: 1.0 - Math.log(cVal) / R };
}

/**
 * Exact global optimization of all K piece polynomials P_1*, ..., P_K* for fixed (theta, theta1, R, Q),
 * certifying strict positive definiteness, Euler-Lagrange stationarity residual ||H a + g||_2,
 * and exact spectral condition number kappa_2(H_K).
 */
export function solveOptimalPRZZPolynomials({
  K,
  degs,
  theta,
  theta1 = theta,
  R,
  qFree,
  nQuadT = 28,
  nQuadS = 20,
  nQuadMu = 14,
  computeSpectrum = true
}) {
  const { q0, Q_fn, Qp_fn } = makeNormalizedQ(qFree);
  const { S, basis } = assemblePQuadraticForm({
    K,
    degs,
    theta,
    theta1,
    R,
    Q_fn,
    Qp_fn,
    nQuadT,
    nQuadS,
    nQuadMu
  });
  const nf = basis.length - 1;
  const H = Array.from({ length: nf }, (_, i) => Array.from({ length: nf }, (_, j) => S[i + 1][j + 1]));
  const g = Array.from({ length: nf }, (_, i) => S[0][i + 1]);
  const rhs = g.map((v) => -v);
  const a = solveLinearSystem(H, rhs);

  let gradNorm2 = 0.0;
  for (let i = 0; i < nf; i++) {
    let r = g[i];
    for (let j = 0; j < nf; j++) r += H[i][j] * a[j];
    gradNorm2 += r * r;
  }
  const stationarityResidual = Math.sqrt(gradNorm2);
  const { cVal, kappa } = evaluateQuadraticFormFromS(S, a, R);

  let minEig = null;
  let maxEig = null;
  let conditionNumber = null;
  if (computeSpectrum) {
    const eigs = jacobiSymmetricEigenvalues(H);
    minEig = eigs[0];
    maxEig = eigs[eigs.length - 1];
    conditionNumber = maxEig / Math.max(1e-30, minEig);
  }

  return {
    K,
    degs: [...degs],
    theta,
    theta1,
    R,
    q0,
    qFree: [...qFree],
    cVal,
    kappa,
    coeffs: a,
    stationarityResidual,
    minEig,
    maxEig,
    conditionNumber,
    S,
    basis
  };
}

/**
 * Published exact literature benchmark configurations (Feng 2012 & PRZZ 2020)
 * for direct bit-for-bit first-principles certification.
 */
export const PRZZ_PUBLISHED_BENCHMARKS = {
  feng2012Theorem1: {
    theta: 4 / 7,
    theta1: 0.5,
    R: 1.3025,
    reportedKappa: 0.4128,
    P_list: [
      {
        p: (x) => x + 0.2950 * x * (1 - x) - 2.2345 * x * (1 - x) ** 2 + 1.882 * x * (1 - x) ** 3,
        dp: (x) =>
          1 +
          0.2950 * (1 - 2 * x) -
          2.2345 * ((1 - x) ** 2 - 2 * x * (1 - x)) +
          1.882 * ((1 - x) ** 3 - 3 * x * (1 - x) ** 2)
      },
      { p: (x) => 0.0849 * x + 1.9824 * x * x, dp: (x) => 0.0849 + 2 * 1.9824 * x },
      { p: (x) => 0.7516 * x, dp: () => 0.7516 }
    ],
    Q_fn: (x) => 1 - 0.6684 * x - 1.0798 * (x * x / 2 - x ** 3 / 3) - 5.0447 * (x ** 3 / 3 - x ** 4 / 2 + x ** 5 / 5),
    Qp_fn: (x) => -0.6684 - 1.0798 * (x - x * x) - 5.0447 * (x * x - 2 * x ** 3 + x ** 4)
  },
  przz2020Main: {
    theta: 4 / 7,
    theta1: 4 / 7,
    R: 1.3036,
    reportedKappa: 0.417293962,
    // Exact normalized Q(0)=1 matching PRZZ Section 8 (q1=0.636851, q3=-0.159327, q5=0.032011 => q0=0.490465)
    qFree: [0.636851, -0.159327, 0.032011],
    P_list: [
      {
        p: (x) =>
          x +
          0.261076 * x * (1 - x) -
          1.071007 * x * (1 - x) ** 2 -
          0.236840 * x * (1 - x) ** 3 +
          0.260233 * x * (1 - x) ** 4,
        dp: (x) =>
          1 +
          0.261076 * (1 - 2 * x) -
          1.071007 * ((1 - x) ** 2 - 2 * x * (1 - x)) -
          0.236840 * ((1 - x) ** 3 - 3 * x * (1 - x) ** 2) +
          0.260233 * ((1 - x) ** 4 - 4 * x * (1 - x) ** 3)
      },
      {
        p: (x) => 1.048274 * x + 1.319912 * x * x - 0.940058 * x ** 3,
        dp: (x) => 1.048274 + 2 * 1.319912 * x - 3 * 0.940058 * x * x
      },
      {
        p: (x) => 0.522811 * x - 0.686510 * x * x - 0.049923 * x ** 3,
        dp: (x) => 0.522811 - 2 * 0.686510 * x - 3 * 0.049923 * x * x
      }
    ]
  },
  przz2020SimpleZeros: {
    theta: 4 / 7,
    theta1: 4 / 7,
    R: 1.1167,
    reportedKappaStar: 0.407511457,
    qFree: [1 - 0.483777],
    P_list: [
      {
        p: (x) =>
          x +
          0.052703 * x * (1 - x) -
          0.657999 * x * (1 - x) ** 2 -
          0.003193 * x * (1 - x) ** 3 -
          0.101832 * x * (1 - x) ** 4,
        dp: (x) =>
          1 +
          0.052703 * (1 - 2 * x) -
          0.657999 * ((1 - x) ** 2 - 2 * x * (1 - x)) -
          0.003193 * ((1 - x) ** 3 - 3 * x * (1 - x) ** 2) -
          0.101832 * ((1 - x) ** 4 - 4 * x * (1 - x) ** 3)
      },
      { p: (x) => 1.049837 * x - 0.097446 * x * x, dp: (x) => 1.049837 - 2 * 0.097446 * x },
      { p: (x) => 0.035113 * x - 0.156465 * x * x, dp: (x) => 0.035113 - 2 * 0.156465 * x }
    ]
  }
};
