/**
 * DETERMINISTIC NODE:TEST UNIT SUITE — RUDNICK-SARNAK n=3 TRIPLE-CORRELATION ENGINE.
 * Zero external dependencies — pure Node.js (>= 18).
 * Author: macxman
 */

import test from "node:test";
import assert from "node:assert/strict";

import {
  gueTripleCumulantFourier,
  ahTripleCumulantFourier,
  numericalTripleCumulantFourier,
  buildTripleCorrelationMatrix,
  solveTripleCorrelationVariational,
  evaluateTripleCrossModel,
  evaluateTripleFunctionalRealSpace,
  rudnickSarnakSimplexWallTable
} from "./tripleCorrelationSimplexEngine.mjs";

test("exact closed-form hexagonal Fourier cumulant and closed-form Poisson 49/9 identity hold to high precision", () => {
  // Exact closed-form Poisson constant-hexagon identity:
  // J_3^Pois(A=1, const) = 1 + 28/9 + 4/3 = 49/9 = 5.444444444444445
  const solPoisConst = solveTripleCorrelationVariational(1.0, "poisson", 1);
  assert.ok(
    Math.abs(solPoisConst.jMin - 49 / 9) < 1e-13,
    `Exact Poisson 49/9 mismatch: got ${solPoisConst.jMin}, exact=${49 / 9}`
  );

  // Direct 2D Fourier integral of 2 S(u) S(v) S(u-v) agrees with closed-form hexagonal tent
  const probes = [
    [0, 0],
    [0.3, 0.2],
    [0.4, -0.25],
    [-0.5, 0.7],
    [0.9, 0.4] // outside H_1 => exact 0
  ];
  for (const [a1, a2] of probes) {
    const exact = gueTripleCumulantFourier(a1, a2);
    const num = numericalTripleCumulantFourier(a1, a2, 16, 64);
    assert.ok(
      Math.abs(exact - num) < 0.03,
      `Hexagonal cumulant mismatch at (${a1},${a2}): exact=${exact}, num=${num}`
    );
  }
  assert.equal(gueTripleCumulantFourier(0, 0), 2);
  assert.equal(gueTripleCumulantFourier(0.5, 0.5), 0);
});

test("Fourier-space Q_3(A) matrix matches direct 2D real-space quadrature S_3[F] on optimal GUE kernel and improves monotonically with A", () => {
  const opt1 = solveTripleCorrelationVariational(1.0, "gue", 7);
  const opt2 = solveTripleCorrelationVariational(2.0, "gue", 7);
  const solConstGue = solveTripleCorrelationVariational(1.0, "gue", 1);

  assert.ok(opt1.isPositiveDefinite, `Q_3^GUE(1) must be SPD, minEig=${opt1.minEig}`);
  assert.ok(opt2.isPositiveDefinite, `Q_3^GUE(2) must be SPD, minEig=${opt2.minEig}`);
  assert.ok(opt1.stationarityResidual < 1e-12);
  assert.ok(opt1.jMin < solConstGue.jMin - 1e-3, `Variational opt ${opt1.jMin} must strictly beat Hex-Fejer ${solConstGue.jMin}`);
  assert.ok(opt2.jMin < opt1.jMin - 0.5, `Larger support A=2 (${opt2.jMin}) must strictly beat A=1 (${opt1.jMin})`);

  // Independent real-space Parseval cross-check on smooth boundary-vanishing kernel (1 - r_hex)^2
  const b = opt1.basis;
  const q = b.quad;
  const cSmooth = new Array(7).fill(0);
  for (let m = 0; m < 7; m++) {
    let dot = 0;
    for (let p = 0; p < q.totalNodes; p++) {
      const u1 = q.x1[p] / b.B;
      const u2 = q.x2[p] / b.B;
      const r = Math.max(Math.abs(u1), Math.abs(u2), Math.abs(u1 + u2));
      dot += q.w[p] * (1 - r) * (1 - r) * b.orthoVals[m][p];
    }
    cSmooth[m] = dot;
  }
  const sc = 1 / (Math.sqrt(3 * b.B * b.B) * cSmooth[0]);
  for (let m = 0; m < 7; m++) cSmooth[m] *= sc;
  const smoothSol = { basis: b, coeffs: cSmooth };

  const fourierGueSmooth = evaluateTripleCrossModel(opt1.Qmat, cSmooth);
  const realGueSmooth = evaluateTripleFunctionalRealSpace(smoothSol, "gue", 6, 20, 6);
  assert.ok(
    Math.abs(fourierGueSmooth - realGueSmooth.total) < 5e-3,
    `GUE smooth Fourier vs real-space mismatch: Fourier=${fourierGueSmooth}, real=${realGueSmooth.total}`
  );

  const mPois = buildTripleCorrelationMatrix(1.0, "poisson", 7);
  const fourierPoisSmooth = evaluateTripleCrossModel(mPois.Qmat, cSmooth);
  const realPoisSmooth = evaluateTripleFunctionalRealSpace(smoothSol, "poisson", 6, 20, 6);
  assert.ok(
    Math.abs(fourierPoisSmooth - realPoisSmooth.total) < 5e-3,
    `Poisson smooth mismatch: Fourier=${fourierPoisSmooth}, real=${realPoisSmooth.total}`
  );

  // GUE level repulsion strictly suppresses 3-level sum below Poisson!
  const fourierPoisOnOpt = evaluateTripleCrossModel(mPois.Qmat, opt1.coeffs);
  assert.ok(opt1.jMin < fourierPoisOnOpt - 3.0);
});

test("Outer Wall 9: 2D Alternative Hypothesis is identically indistinguishable from GUE at A <= 1 and splits for A > 1", () => {
  const mGue1 = buildTripleCorrelationMatrix(1.0, "gue", 7);
  const mAh1 = buildTripleCorrelationMatrix(1.0, "ah", 7);
  let maxDiff1 = 0;
  for (let i = 0; i < 7; i++) {
    for (let j = 0; j < 7; j++) {
      maxDiff1 = Math.max(maxDiff1, Math.abs(mGue1.Qmat[i][j] - mAh1.Qmat[i][j]));
    }
  }
  assert.equal(maxDiff1, 0, `AH and GUE 3-level matrices must be bit-identical at A=1, got ${maxDiff1}`);

  // At A = 1.6 > 1, the 6 nearest Bragg satellite hexagons enter H_A and split AH from GUE!
  const solGue16 = solveTripleCorrelationVariational(1.6, "gue", 7);
  const mAh16 = buildTripleCorrelationMatrix(1.6, "ah", 7);
  const jOnAh = evaluateTripleCrossModel(mAh16.Qmat, solGue16.coeffs);
  assert.ok(
    Math.abs(jOnAh - solGue16.jMin) > 1e-3,
    `AH must split from GUE at A=1.6: jGUE=${solGue16.jMin}, jAH=${jOnAh}`
  );

  // Bragg satellite check at (2, 0)
  assert.equal(gueTripleCumulantFourier(2, 0), 0);
  assert.equal(ahTripleCumulantFourier(2, 0), 2);

  // General n-level simplex wall check
  const wall = rudnickSarnakSimplexWallTable([2, 3, 4, 5]);
  assert.equal(wall[1].nearestAhBraggCount, 6);
  assert.ok(wall.every((row) => !row.breaksAhUnconditionally && row.ahIndistinguishableUpToA === 1.0));
});
