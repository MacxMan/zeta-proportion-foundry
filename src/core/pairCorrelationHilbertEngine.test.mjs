/**
 * FIRST-PRINCIPLES UNIT TESTS — EXACT HILBERT-SPACE PAIR-CORRELATION ENGINE
 * Verifies exact Montgomery-Taylor 67.25007% theorem, 14-digit Legendre-Galerkin
 * Fredholm convergence, exact GUE/AH indistinguishability for A <= 1, and clean
 * separation for A > 1.
 *
 * Run: node --test src/core/pairCorrelationHilbertEngine.test.mjs
 * Author: macxman
 */

import test from "node:test";
import assert from "node:assert/strict";

import {
  exactFejerBound,
  exactMontgomeryTaylorBound,
  evalMontgomeryTaylorF,
  evalMontgomeryTaylorKernel,
  evalMontgomeryTaylorKernelImag,
  findExtremizerRoots,
  solvePairCorrelationFredholm,
  evaluateCrossModelFunctional
} from "./pairCorrelationHilbertEngine.mjs";

test("exact Legendre-Galerkin Fredholm solver reproduces Montgomery-Taylor 67.25007% to < 1e-13", () => {
  const exact = exactMontgomeryTaylorBound(1.0);
  const fejer = exactFejerBound(1.0);

  assert.ok(Math.abs(fejer.p1Simple - 2 / 3) < 1e-15, "Fejer bound must be exact 2/3");
  assert.ok(
    Math.abs(exact.p1Simple - 0.6725007036794115) < 1e-13,
    `Montgomery-Taylor bound mismatch: ${exact.p1Simple}`
  );
  assert.ok(exact.p1Simple > fejer.p1Simple + 0.0058, "Hilbert extremizer must strictly beat Fejer 2/3");

  for (const A of [0.6, 0.85, 1.0]) {
    const ana = exactMontgomeryTaylorBound(A);
    const num = solvePairCorrelationFredholm({ A, model: "montgomery", nBasis: 10, nQuad: 14 });
    assert.ok(num.isPositiveDefinite, `Fredholm operator at A=${A} must be SPD`);
    assert.ok(num.stationarityResidual < 1e-13, `Residual too large: ${num.stationarityResidual}`);
    assert.ok(
      Math.abs(num.jMin - ana.jMin) < 1e-13,
      `Galerkin J_min=${num.jMin} disagrees with closed-form ${ana.jMin} at A=${A}`
    );
  }
});

test("GUE pair correlation beats Fejer and climbs monotonically from 67.25% (A=1) to 93.23% (A=2) to >97% (A=4)", () => {
  const s1 = solvePairCorrelationFredholm({ A: 1.0, model: "gue", nBasis: 10, nQuad: 14 });
  const s2 = solvePairCorrelationFredholm({ A: 2.0, model: "gue", nBasis: 12, nQuad: 14 });
  const s4 = solvePairCorrelationFredholm({ A: 4.0, model: "gue", nBasis: 14, nQuad: 14 });

  assert.ok(s1.isPositiveDefinite && s2.isPositiveDefinite && s4.isPositiveDefinite);
  assert.ok(s2.p1Simple > exactFejerBound(2.0).p1Simple + 0.015, `A=2 must beat Fejer (0.9167): ${s2.p1Simple}`);
  assert.ok(s2.p1Simple > 0.932 && s2.p1Simple < 0.933, `Unexpected A=2 GUE bound: ${s2.p1Simple}`);
  assert.ok(s4.p1Simple > 0.97 && s4.p1Simple < 0.999, `Unexpected A=4 GUE bound: ${s4.p1Simple}`);
  assert.ok(s1.p1Simple < s2.p1Simple && s2.p1Simple < s4.p1Simple);
});

test("Outer Wall 8: Alternative Hypothesis is strictly indistinguishable from GUE at A <= 1 and splits for A > 1", () => {
  const g1 = solvePairCorrelationFredholm({ A: 1.0, model: "gue", nBasis: 10, nQuad: 14 });
  const a1 = solvePairCorrelationFredholm({ A: 1.0, model: "ah", nBasis: 10, nQuad: 14 });
  assert.ok(
    Math.abs(g1.jMin - a1.jMin) < 1e-13,
    `GUE and AH must be identical at A=1, got diff ${Math.abs(g1.jMin - a1.jMin)}`
  );

  // At A = 2.0 (beyond the A=1 Fourier-support wall), GUE and AH separate sharply!
  const g2 = solvePairCorrelationFredholm({ A: 2.0, model: "gue", nBasis: 12, nQuad: 14 });
  const a2 = solvePairCorrelationFredholm({ A: 2.0, model: "ah", nBasis: 12, nQuad: 14 });
  const ahEvalOnGueOpt = evaluateCrossModelFunctional(a2.Kmat, g2.coeffs);
  assert.ok(
    Math.abs(ahEvalOnGueOpt - g2.jMin) > 0.05,
    `A=2.0 must separate GUE (${g2.jMin}) from AH (${ahEvalOnGueOpt})`
  );

  // Dual complementary-slackness roots & BGSTB Paley-Wiener off-line leakage
  const roots = findExtremizerRoots(1.0, 4);
  assert.equal(roots.length, 4);
  for (const r of roots) {
    assert.ok(Math.abs(evalMontgomeryTaylorF(1.0, r)) < 1e-12);
    assert.ok(evalMontgomeryTaylorKernel(1.0, r) < 1e-24);
  }
  assert.ok(Math.abs(evalMontgomeryTaylorKernel(1.0, 0) - 1) < 1e-14);
  const leak0 = evalMontgomeryTaylorKernelImag(1.0, 0);
  const leakHalf = evalMontgomeryTaylorKernelImag(1.0, 0.5);
  const leakOne = evalMontgomeryTaylorKernelImag(1.0, 1.0);
  assert.ok(Math.abs(leak0 - 1) < 1e-14);
  assert.ok(leakHalf > 2.0 && leakOne > 11.0, `Paley-Wiener leakage must explode: ${leakHalf}, ${leakOne}`);
});
