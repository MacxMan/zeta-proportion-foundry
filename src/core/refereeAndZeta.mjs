/**
 * EXACT HURWITZ ZETA, REAL DIRICHLET L-FUNCTION ZERO FINDER,
 * AND FROZEN STATISTICAL REFEREE HARNESS.
 *
 * Zero external dependencies — pure Node.js (>= 18).
 * Author: macxman
 */

import crypto from "node:crypto";
import { kroneckerSymbol } from "./dedekindAndArtin.mjs";

// ============================================================================
// COMPLEX ARITHMETIC, LANCZOS LOG-GAMMA & EXACT HURWITZ ZETA
// ============================================================================

export function cAdd(a, b) { return [a[0] + b[0], a[1] + b[1]]; }
export function cSub(a, b) { return [a[0] - b[0], a[1] - b[1]]; }
export function cMul(a, b) { return [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]]; }
export function cDiv(a, b) {
  const d = b[0] * b[0] + b[1] * b[1];
  return [(a[0] * b[0] + a[1] * b[1]) / d, (a[1] * b[0] - a[0] * b[1]) / d];
}
export function cPowRealBase(x, s) {
  const lx = Math.log(x);
  const mag = Math.exp(s[0] * lx);
  const ang = s[1] * lx;
  return [mag * Math.cos(ang), mag * Math.sin(ang)];
}

const LANCZOS_G = 7;
const LANCZOS_P = [
  0.99999999999980993, 676.5203681218851, -1259.1392167224028,
  771.32342877765313, -176.61502916214059, 12.507343278686905,
  -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7
];

export function cLogGamma(z) {
  const zm1 = [z[0] - 1, z[1]];
  let xRe = LANCZOS_P[0], xIm = 0;
  for (let i = 1; i < LANCZOS_P.length; i++) {
    const den = (zm1[0] + i) ** 2 + zm1[1] ** 2;
    xRe += (LANCZOS_P[i] * (zm1[0] + i)) / den;
    xIm -= (LANCZOS_P[i] * zm1[1]) / den;
  }
  const t = [zm1[0] + LANCZOS_G + 0.5, zm1[1]];
  const logT = [Math.log(Math.hypot(t[0], t[1])), Math.atan2(t[1], t[0])];
  const logX = [Math.log(Math.hypot(xRe, xIm)), Math.atan2(xIm, xRe)];
  const zHalf = [zm1[0] + 0.5, zm1[1]];
  const prod = cMul(zHalf, logT);
  return [
    0.5 * Math.log(2 * Math.PI) + prod[0] - t[0] + logX[0],
    prod[1] - t[1] + logX[1]
  ];
}

const BERNOULLI_2K = [
  1 / 6, -1 / 30, 1 / 42, -1 / 30, 5 / 66, -691 / 2730, 7 / 6
];

export function hurwitzZeta(s, a, NIn = 0) {
  const N = NIn > 0 ? NIn : Math.max(16, Math.ceil(0.55 * Math.abs(s[1]) + 14));
  let sumRe = 0, sumIm = 0;
  const negS = [-s[0], -s[1]];
  for (let n = 0; n < N; n++) {
    const term = cPowRealBase(n + a, negS);
    sumRe += term[0]; sumIm += term[1];
  }
  const Na = N + a;
  const pInt = cDiv(cPowRealBase(Na, [1 - s[0], -s[1]]), [s[0] - 1, s[1]]);
  sumRe += pInt[0]; sumIm += pInt[1];

  const pHalf = cPowRealBase(Na, negS);
  sumRe += 0.5 * pHalf[0]; sumIm += 0.5 * pHalf[1];

  let rising = [s[0], s[1]];
  let fact = 2.0;
  let invNa2 = 1.0 / (Na * Na);
  let basePow = cPowRealBase(Na, [-s[0] - 1, -s[1]]);
  for (let k = 1; k <= BERNOULLI_2K.length; k++) {
    const coeff = BERNOULLI_2K[k - 1] / fact;
    const term = cMul(rising, basePow);
    sumRe += coeff * term[0];
    sumIm += coeff * term[1];
    if (k < BERNOULLI_2K.length) {
      rising = cMul(rising, [s[0] + 2 * k - 1, s[1]]);
      rising = cMul(rising, [s[0] + 2 * k, s[1]]);
      fact *= (2 * k + 1) * (2 * k + 2);
      basePow = [basePow[0] * invNa2, basePow[1] * invNa2];
    }
  }
  return [sumRe, sumIm];
}

export function zetaHardyZ(t) {
  const lg = cLogGamma([0.25, 0.5 * t]);
  const th = lg[1] - 0.5 * t * Math.log(Math.PI);
  const z = hurwitzZeta([0.5, t], 1.0);
  return z[0] * Math.cos(th) - z[1] * Math.sin(th);
}

export function dirichletQuadraticHardyZ(t, D) {
  const q = Math.abs(D);
  const parity = D < 0 ? 1 : 0;
  let re = 0, im = 0;
  for (let a = 1; a < q; a++) {
    const chi = kroneckerSymbol(D, a);
    if (chi === 0) continue;
    const hz = hurwitzZeta([0.5, t], a / q);
    re += chi * hz[0];
    im += chi * hz[1];
  }
  const qNegS = cPowRealBase(q, [-0.5, -t]);
  const Lval = cMul(qNegS, [re, im]);
  const lg = cLogGamma([0.25 + 0.5 * parity, 0.5 * t]);
  const th = lg[1] + 0.5 * t * Math.log(q / Math.PI);
  return Lval[0] * Math.cos(th) - Lval[1] * Math.sin(th);
}

function refineRoot(f, a, b, tol = 1e-10) {
  let lo = a, hi = b, flo = f(lo);
  for (let it = 0; it < 50; it++) {
    const mid = 0.5 * (lo + hi);
    if (hi - lo < tol) return mid;
    const fmid = f(mid);
    if (flo * fmid <= 0) hi = mid;
    else { lo = mid; flo = fmid; }
  }
  return 0.5 * (lo + hi);
}

export function findCriticalZeros(f, tStart, tEnd, conductorQ = 1, fineFactor = 7) {
  const zeros = [];
  let t = tStart;
  let prev = f(t);
  while (t < tEnd) {
    const meanSp = (2 * Math.PI) / Math.max(1.5, Math.log((conductorQ * Math.max(8, t)) / (2 * Math.PI)));
    const dt = Math.min(0.20, meanSp / fineFactor);
    const tNext = Math.min(tEnd, t + dt);
    const next = f(tNext);
    if ((prev > 0 && next <= 0) || (prev < 0 && next >= 0)) {
      zeros.push(refineRoot(f, t, tNext, 1e-10));
    }
    t = tNext;
    prev = next;
  }
  return zeros;
}

export function meanSpacingRatioR(vals) {
  let sum = 0, cnt = 0;
  for (let i = 1; i + 1 < vals.length; i++) {
    const s1 = vals[i] - vals[i - 1];
    const s2 = vals[i + 1] - vals[i];
    const mx = Math.max(s1, s2);
    if (mx > 1e-14) {
      sum += Math.min(s1, s2) / mx;
      cnt++;
    }
  }
  return cnt > 0 ? sum / cnt : 0;
}

export function unfoldLocalMean(vals) {
  const n = vals.length;
  const meanSp = (vals[n - 1] - vals[0]) / Math.max(1, n - 1);
  return vals.map((v) => (v - vals[0]) / Math.max(1e-12, meanSp));
}

// ============================================================================
// DETERMINISTIC PRNG & FROZEN STATISTICAL REFEREE HARNESS
// ============================================================================

export function makeRNG(seed = 3030) {
  let a = seed >>> 0;
  function rand() {
    a |= 0;
    a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  }
  function randn() {
    const u1 = Math.max(1e-15, rand());
    const u2 = rand();
    return Math.sqrt(-2.0 * Math.log(u1)) * Math.cos(2.0 * Math.PI * u2);
  }
  return { rand, randn };
}

export function computeAUC(scores, labels) {
  const pairs = Array.from(scores, (s, i) => ({ s, y: labels[i] }));
  pairs.sort((a, b) => a.s - b.s);
  let pos = 0, neg = 0;
  for (const p of pairs) if (p.y === 1) pos++; else neg++;
  if (pos === 0 || neg === 0) return 0.5;
  let rankSum = 0;
  let i = 0;
  while (i < pairs.length) {
    let j = i;
    while (j + 1 < pairs.length && pairs[j + 1].s === pairs[i].s) j++;
    const avgRank = 0.5 * (i + j) + 1;
    for (let k = i; k <= j; k++) if (pairs[k].y === 1) rankSum += avgRank;
    i = j + 1;
  }
  return (rankSum - (pos * (pos + 1)) / 2) / (pos * neg);
}

export function evaluatePredictor(scores, labels, seed = 9001, nBoot = 2000, nPerm = 1500) {
  const rng = makeRNG(seed);
  const n = scores.length;
  const auc = computeAUC(scores, labels);

  let sumB = 0, sumB2 = 0;
  const bs = new Array(n);
  const by = new Uint8Array(n);
  for (let b = 0; b < nBoot; b++) {
    for (let i = 0; i < n; i++) {
      const idx = Math.floor(rng.rand() * n);
      bs[i] = scores[idx];
      by[i] = labels[idx];
    }
    const v = computeAUC(bs, by);
    sumB += v;
    sumB2 += v * v;
  }
  const meanB = sumB / nBoot;
  const se = Math.sqrt(Math.max(1e-12, sumB2 / nBoot - meanB * meanB));
  const zVsNull = Number(((auc - 0.5) / se).toFixed(2));

  const permY = Uint8Array.from(labels);
  let extreme = 0;
  const obsDist = Math.abs(auc - 0.5);
  for (let p = 0; p < nPerm; p++) {
    for (let i = n - 1; i > 0; i--) {
      const j = Math.floor(rng.rand() * (i + 1));
      const tmp = permY[i]; permY[i] = permY[j]; permY[j] = tmp;
    }
    if (Math.abs(computeAUC(scores, permY) - 0.5) >= obsDist - 1e-12) extreme++;
  }
  const pVal = Number(((extreme + 1) / (nPerm + 1)).toFixed(4));
  return { auc: Number(auc.toFixed(4)), se: Number(se.toFixed(4)), zVsNull, pVal };
}

export const REFEREE_CONFIG = Object.freeze({
  suite: "zeta-proportion-foundry-v1",
  minMarginOverBaseline: 0.10,
  maxPVal: 0.005,
  nBoot: 2000,
  nPerm: 1500
});

export const REFEREE_HASH = crypto
  .createHash("sha256")
  .update(JSON.stringify(REFEREE_CONFIG))
  .digest("hex")
  .slice(0, 16);
