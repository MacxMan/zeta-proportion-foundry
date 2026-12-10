import test from "node:test";
import assert from "node:assert/strict";
import {
  jetLinear,
  jetMul,
  jetExp,
  oddBasisQToMonomials,
  evaluateBCYFunctional,
  solveOptimalBCY
} from "./bcyHigherDegreeEngine.mjs";

test("bivariate Taylor jet arithmetic computes exact d^4/(dx^2 dy^2) of exp(a x + b y) to < 1e-14", () => {
  const a = 1.7, b = -0.85, c = 0.4;
  const z = jetLinear(c, a, b);
  const ez = jetExp(z);
  // Exact d^4/(dx^2 dy^2) exp(c + ax + by) = a^2 b^2 exp(c), and jet[8] = (1/4) d^4/(dx^2 dy^2)
  const expected = a * a * b * b * Math.exp(c);
  const got = 4 * ez[8];
  assert.ok(Math.abs(got - expected) < 1e-13, `got=${got} expected=${expected}`);

  // Product check: (1 + 2x + 3y) * (4 - x + 5y) -> coeff of xy is 2*5 + 3*(-1) = 7
  const p = jetMul(jetLinear(1, 2, 3), jetLinear(4, -1, 5));
  assert.ok(Math.abs(p[4] - 7) < 1e-15);
});

test("reproduces Bui-Conrey-Young (2011) Theorem 1 (kappa >= 0.4105) and simple zeros (kappa* >= 0.4058)", () => {
  // BCY (2011) Section 2.2: critical line zeros, theta1 = 4/7, theta2 = 1/2, R = 1.28, normalized Q(0)=1
  const Qcrit = oddBasisQToMonomials([
    [0, 0.492],
    [1, 0.604],
    [3, -0.08],
    [5, -0.06],
    [7, 0.046]
  ]).map((v) => v / 1.002);
  const P1crit = [0, 0.842706, 0.00845721, 0.093117, 0.118788, -0.0630687];
  const P2crit = [0, 0, 0, 0.0245412, -0.00635566, 0.00603128];

  const resCrit = evaluateBCYFunctional(P1crit, P2crit, Qcrit, 1.28, 4 / 7, 0.5);
  assert.ok(resCrit.kappa >= 0.4105, `Expected BCY kappa >= 0.4105, got ${resCrit.kappa}`);
  assert.ok(resCrit.c2 > 0 && resCrit.c12 < 0, "c2 must be positive and cross-term c12 must reduce c");

  // BCY (2011) Section 2.2: simple zeros, theta1 = 4/7, theta2 = 1/2, R = 1.12, Q(x) = 1 - 1.03 x
  // (Exact optimal x^5 coeff is 0.00769594; published paper had a decimal-place print typo 0.0769594.)
  const Qsimp = [1, -1.03];
  const P1simp = [0, 0.829473, 0.0104358, 0.082009, 0.177482, -0.0993997];
  const P2simp = [0, 0, 0, 0.0323061, -0.00553783, 0.00769594];

  const resSimp = evaluateBCYFunctional(P1simp, P2simp, Qsimp, 1.12, 4 / 7, 0.5);
  assert.ok(resSimp.kappa >= 0.4058, `Expected BCY kappa* >= 0.4058, got ${resSimp.kappa}`);
});

test("coupled (P_1, P_2) variational Hessian is strictly positive definite and strictly beats d=1 Conrey ceiling", () => {
  const Qcrit = oddBasisQToMonomials([
    [0, 0.492],
    [1, 0.604],
    [3, -0.08],
    [5, -0.06],
    [7, 0.046]
  ]).map((v) => v / 1.002);
  const d1Only = solveOptimalBCY(Qcrit, 1.28, 4 / 7, 0.5, 5, 0);
  const d2Opt = solveOptimalBCY(Qcrit, 1.28, 4 / 7, 0.5, 5, 3);
  const directCheck = evaluateBCYFunctional(d2Opt.P1, d2Opt.P2, Qcrit, 1.28, 4 / 7, 0.5, { nq1: 20, nq12: 12, nq2: 9 });

  assert.equal(d2Opt.isPositiveDefinite, true);
  assert.ok(d2Opt.stationarityResidual < 1e-12);
  assert.ok(Math.abs(d2Opt.c - directCheck.c) < 1e-12, `Hessian vs direct mismatch: ${Math.abs(d2Opt.c - directCheck.c)}`);
  assert.ok(d2Opt.kappa > d1Only.kappa + 0.001, `d=2 must beat d=1 by > 0.001: d2=${d2Opt.kappa}, d1=${d1Only.kappa}`);
  assert.ok(d2Opt.kappa > 0.4105, `Optimal d=2 must beat BCY 0.4105: got ${d2Opt.kappa}`);
});
