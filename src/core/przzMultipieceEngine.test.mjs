import test from "node:test";
import assert from "node:assert/strict";
import {
  makeNormalizedQ,
  evaluateFengPRZZFunctional,
  solveOptimalPRZZPolynomials,
  PRZZ_PUBLISHED_BENCHMARKS
} from "./przzMultipieceEngine.mjs";

test("makeNormalizedQ enforces Q(0)=1 and exact odd-derivative symmetry Q'(x)=Q'(1-x)", () => {
  const { Q_fn, Qp_fn } = makeNormalizedQ([0.636851, -0.159327, 0.032011]);
  assert.ok(Math.abs(Q_fn(0) - 1.0) < 1e-15);
  for (const x of [0.1, 0.23, 0.37, 0.49]) {
    assert.ok(Math.abs(Qp_fn(x) - Qp_fn(1 - x)) < 1e-14);
  }
});

test("reproduces PRZZ (2020) main theorem 0.417293962 and simple zeros 0.407511457 to < 2e-6 and < 1e-8", () => {
  const m = PRZZ_PUBLISHED_BENCHMARKS.przz2020Main;
  const qm = makeNormalizedQ(m.qFree);
  const resM = evaluateFengPRZZFunctional({
    theta: m.theta,
    theta1: m.theta1,
    R: m.R,
    P_list: m.P_list,
    Q_fn: qm.Q_fn,
    Qp_fn: qm.Qp_fn,
    nQuadT: 32,
    nQuadS: 22,
    nQuadMu: 16
  });
  assert.ok(Math.abs(resM.kappa - m.reportedKappa) < 1e-7, `Expected ~${m.reportedKappa}, got ${resM.kappa}`);

  const s = PRZZ_PUBLISHED_BENCHMARKS.przz2020SimpleZeros;
  const qs = makeNormalizedQ(s.qFree);
  const resS = evaluateFengPRZZFunctional({
    theta: s.theta,
    theta1: s.theta1,
    R: s.R,
    P_list: s.P_list,
    Q_fn: qs.Q_fn,
    Qp_fn: qs.Qp_fn,
    nQuadT: 32,
    nQuadS: 22,
    nQuadMu: 16
  });
  assert.ok(Math.abs(resS.kappa - s.reportedKappaStar) < 1e-8, `Expected ~${s.reportedKappaStar}, got ${resS.kappa}`);
});

test("reproduces Feng (2012) Theorem 1 (theta=4/7, theta1=1/2) >= 0.41277", () => {
  const f = PRZZ_PUBLISHED_BENCHMARKS.feng2012Theorem1;
  const res = evaluateFengPRZZFunctional({
    theta: f.theta,
    theta1: f.theta1,
    R: f.R,
    P_list: f.P_list,
    Q_fn: f.Q_fn,
    Qp_fn: f.Qp_fn
  });
  assert.ok(Math.abs(res.kappa - 0.41278) < 5e-5);
});

test("exact K-piece bilinear Hessian is strictly positive definite and K=4 surpasses PRZZ 2020 on both kappa and kappa*", () => {
  const qMain = [0.636851, -0.159327, 0.032011];
  const k3 = solveOptimalPRZZPolynomials({ K: 3, degs: [4, 3, 3], theta: 4 / 7, R: 1.30201, qFree: qMain });
  const k4 = solveOptimalPRZZPolynomials({ K: 4, degs: [5, 4, 4, 3], theta: 4 / 7, R: 1.30201, qFree: qMain });
  assert.ok(k3.minEig > 0 && k4.minEig > 0);
  assert.ok(k3.stationarityResidual < 1e-12 && k4.stationarityResidual < 1e-12);
  assert.ok(k3.kappa > 0.417293962);
  assert.ok(k4.kappa > k3.kappa);
  assert.ok(k4.conditionNumber > k3.conditionNumber);

  const s4 = solveOptimalPRZZPolynomials({ K: 4, degs: [5, 4, 3, 3], theta: 4 / 7, R: 1.1167, qFree: [1 - 0.483777] });
  assert.ok(s4.minEig > 0);
  assert.ok(s4.kappa > 0.407518);
});
