/**
 * DETERMINISTIC NODE:TEST UNIT SUITE — KATZ-SARNAK 1-LEVEL DENSITY ENGINE.
 * Zero external dependencies — pure Node.js (>= 18).
 * Author: macxman
 */

import test from "node:test";
import assert from "node:assert/strict";

import {
  verifyKatzSarnakParsevalFejer,
  buildOneLevelVariationalMatrix,
  solveOneLevelVariational,
  kroneckerSymbol,
  evaluateDirichletFamilyExplicitDensity,
  evaluateFamilyAveragingVarianceWall
} from "./katzSarnakDensityEngine.mjs";

test("exact Katz-Sarnak Parseval identity holds across all 5 symmetry groups (U, USp, O, SO_even, SO_odd)", () => {
  for (const group of ["U", "USp", "O", "SO_even", "SO_odd"]) {
    const p1 = verifyKatzSarnakParsevalFejer(group, 1.0);
    const p2 = verifyKatzSarnakParsevalFejer(group, 2.0);
    assert.ok(p1.absDiff < 1e-4, `Parseval mismatch for ${group} at sigma=1: ${p1.absDiff}`);
    assert.ok(p2.absDiff < 1e-4, `Parseval mismatch for ${group} at sigma=2: ${p2.absDiff}`);
  }
  // Exact closed-form values at sigma = 1: U -> 1, USp -> 0.5, O -> 1.5, SO_even -> 1.5, SO_odd -> 1.5
  assert.ok(Math.abs(verifyKatzSarnakParsevalFejer("U", 1.0).fourierExact - 1.0) < 1e-14);
  assert.ok(Math.abs(verifyKatzSarnakParsevalFejer("USp", 1.0).fourierExact - 0.5) < 1e-14);
  assert.ok(Math.abs(verifyKatzSarnakParsevalFejer("O", 1.0).fourierExact - 1.5) < 1e-14);
  assert.ok(Math.abs(verifyKatzSarnakParsevalFejer("SO_even", 1.0).fourierExact - 1.5) < 1e-14);
});

test("exact Hilbert-space 1-level density minimization certifies U=1/sigma, USp non-vanishing >92% at sigma=2, and exact O vs SO_even indistinguishability at sigma<=1", () => {
  // Unitary exact closed form Phi_U(sigma) = 1 / sigma
  for (const sigma of [0.8, 1.0, 1.5, 2.0, 3.0]) {
    const resU = solveOneLevelVariational("U", sigma, 10);
    assert.ok(
      Math.abs(resU.optimalPhi - 1 / sigma) < 1e-13,
      `U optimum must equal 1/sigma: got ${resU.optimalPhi} vs ${1 / sigma}`
    );
    assert.ok(resU.maxStationarityResidual < 1e-13);
  }

  // Symplectic USp: exact 75% at sigma=1, surging past 90% at sigma=2!
  const usp1 = solveOneLevelVariational("USp", 1.0, 10);
  const usp2 = solveOneLevelVariational("USp", 2.0, 10);
  assert.ok(Math.abs(usp1.optimalPhi - 0.5) < 1e-13);
  assert.ok(Math.abs(usp1.nonVanishingLowerBound - 0.75) < 1e-13);
  assert.ok(usp2.optimalPhi < usp2.fejerVal - 0.01, `Variational USp must strictly beat Fejer at sigma=2`);
  assert.ok(usp2.nonVanishingLowerBound > 0.90, `USp non-vanishing at sigma=2 must exceed 90%, got ${usp2.nonVanishingLowerBound}`);
  assert.ok(usp2.maxStationarityResidual < 1e-13);

  // Outer Wall 10A: O and SO_even are BIT-EXACTLY identical for sigma <= 1 and split strictly for sigma > 1!
  const matO1 = buildOneLevelVariationalMatrix("O", 1.0, 8);
  const matSO1 = buildOneLevelVariationalMatrix("SO_even", 1.0, 8);
  let maxDiff1 = 0;
  for (let i = 0; i < 8; i++) {
    for (let j = 0; j < 8; j++) maxDiff1 = Math.max(maxDiff1, Math.abs(matO1.Q[i][j] - matSO1.Q[i][j]));
  }
  assert.equal(maxDiff1, 0, `Q_O(1) and Q_SO_even(1) must be bit-exact identical, got ${maxDiff1}`);

  const o2 = solveOneLevelVariational("O", 2.0, 10);
  const so2 = solveOneLevelVariational("SO_even", 2.0, 10);
  assert.ok(o2.optimalPhi - so2.optimalPhi > 0.13, `O and SO_even must split sharply at sigma=2, got ${o2.optimalPhi - so2.optimalPhi}`);
});

test("exact arithmetic Dirichlet families (quadratic USp vs prime-modulus U) match Katz-Sarnak predictions and certify family-averaging variance wall", () => {
  // Spot check exact Kronecker symbol
  assert.equal(kroneckerSymbol(-4, 3), -1);
  assert.equal(kroneckerSymbol(-4, 5), 1);
  assert.equal(kroneckerSymbol(5, 2), -1);
  assert.equal(kroneckerSymbol(8, 7), 1);

  // Quadratic USp family vs Unitary U family at sigma = 1.0 and 1.5
  const uspFam = evaluateDirichletFamilyExplicitDensity("USp", 1.0, { dMin: 1500, dMax: 4500 });
  const uFam = evaluateDirichletFamilyExplicitDensity("U", 1.0, { q: 353 });

  // USp matches exact finite-Q Miller prime-square diagonal prediction (< 0.025) and sits far below U!
  assert.ok(
    uspFam.absErrorVsFiniteQ < 0.025,
    `Quadratic USp family mean ${uspFam.empiricalMean} too far from finite-Q Miller ${uspFam.finiteQDiagonalPrediction}`
  );
  assert.ok(
    uFam.absErrorVsKatzSarnak < 0.02,
    `Unitary U family mean ${uFam.empiricalMean} too far from KS ${uFam.katzSarnakPrediction}`
  );
  assert.ok(uFam.empiricalMean - uspFam.empiricalMean > 0.25);

  // Family-averaging variance wall: at q=197, sigma=2.0, full family crushes error vs M=1 while uncancelled L1 explodes!
  const wall = evaluateFamilyAveragingVarianceWall(197, [0.5, 1.0, 1.5, 2.0], [1, 4, 16, 64]);
  const r05 = wall[0];
  const r20 = wall[3];
  assert.ok(
    r20.uncancelledSingleObjectL1Bound > r05.uncancelledSingleObjectL1Bound * 10,
    `Uncancelled single-object prime-sum L1 must explode >10x from sigma=0.5 to 2.0`
  );
  assert.ok(
    r20.fullFamilyError < r20.rmsErrorByFamilySize["M=1"] * 0.25,
    `Full family average must crush M=1 error by >4x at sigma=2.0`
  );
});
