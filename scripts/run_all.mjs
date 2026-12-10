#!/usr/bin/env node
/**
 * UNIFIED FROZEN-REFEREE VERIFICATION RUNNER
 * Executes all 10 campaigns of zeta-proportion-foundry, verifies every exact theorem,
 * statistical referee check, and outer-wall obstruction, and writes the machine-readable
 * receipt to receipts/latest_verification.json.
 *
 * Zero external dependencies — pure Node.js (>= 18).
 * Author: macxman
 */

import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

import { REFEREE_CONFIG, REFEREE_HASH } from "../src/core/refereeAndZeta.mjs";
import { runCampaign1 } from "../src/campaign1_levinson_conrey_variational.mjs";
import { runCampaign2 } from "../src/campaign2_przz_multipiece_mollifier.mjs";
import { runCampaign3 } from "../src/campaign3_dedekind_erh_class_number.mjs";
import { runCampaign4 } from "../src/campaign4_nonabelian_artin_s3_langlands.mjs";
import { runCampaign5 } from "../src/campaign5_zero_density_and_prime_gap_cascade.mjs";
import { runCampaign6 } from "../src/campaign6_przz_kpiece_optimization.mjs";
import { runCampaign7 } from "../src/campaign7_bcy_higher_degree_mollifier.mjs";
import { runCampaign8 } from "../src/campaign8_pair_correlation_hilbert_bounds.mjs";
import { runCampaign9 } from "../src/campaign9_triple_correlation_simplex_wall.mjs";
import { runCampaign10 } from "../src/campaign10_katz_sarnak_family_density_wall.mjs";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const REPO_ROOT = path.resolve(__dirname, "..");

const tStart = Date.now();
const runners = [
  runCampaign1,
  runCampaign2,
  runCampaign3,
  runCampaign4,
  runCampaign5,
  runCampaign6,
  runCampaign7,
  runCampaign8,
  runCampaign9,
  runCampaign10
];

console.log("========================================================================");
console.log("  ZETA-PROPORTION-FOUNDRY — FROZEN-REFEREE 10-CAMPAIGN VERIFICATION");
console.log(`  Referee Hash: ${REFEREE_HASH} | Node ${process.version}`);
console.log("========================================================================");

const results = [];
let passed = 0;

for (let i = 0; i < runners.length; i++) {
  const res = runners[i]();
  results.push(res);
  if (res.verified) passed++;
  const badge = res.verified ? "[PASS]" : "[FAIL]";
  console.log(`${badge} ${res.campaign} (${res.elapsedMs} ms)`);
}

const totalMs = Date.now() - tStart;
const allVerified = passed === runners.length;

const receipt = {
  repository: "zeta-proportion-foundry",
  author: "macxman",
  nodeVersion: process.version,
  refereeConfig: REFEREE_CONFIG,
  refereeHash: REFEREE_HASH,
  summary: {
    verifiedCount: passed,
    totalCampaigns: runners.length,
    allVerified,
    totalElapsedMs: totalMs
  },
  campaigns: results
};

const receiptsDir = path.join(REPO_ROOT, "receipts");
fs.mkdirSync(receiptsDir, { recursive: true });
const receiptPath = path.join(receiptsDir, "latest_verification.json");
fs.writeFileSync(receiptPath, JSON.stringify(receipt, null, 2) + "\n", "utf8");

console.log("------------------------------------------------------------------------");
console.log(`  SUMMARY: ${passed}/${runners.length} VERIFIED in ${(totalMs / 1000).toFixed(2)}s`);
console.log(`  Receipt written to: receipts/latest_verification.json`);
console.log("========================================================================");

if (!allVerified) {
  for (const r of results) {
    if (!r.verified) {
      console.error("\nFAILED CAMPAIGN DIAGNOSTIC:");
      console.error(JSON.stringify(r, null, 2));
    }
  }
  process.exit(1);
}
