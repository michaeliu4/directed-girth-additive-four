"use strict";

// Optional direct certificate check using the same arithmetic engine as low.js.
// It checks saved bounds; it does not replay or certify saved search-cell counts.
const fs = require("fs");
const path = require("path");
const { validateProfiles } = require("./low.js");
const filename = process.argv[2] || path.join(__dirname, "lower-profiles.json");
const records = validateProfiles(JSON.parse(fs.readFileSync(filename, "utf8")));
const totals = { coordinates: 0, seeds: 0, growthOrPrevious: 0, enclosure: 0 };
let minimum = null;
for (const record of records) {
  totals.coordinates += record.profile.length;
  for (const key of ["seeds", "growthOrPrevious", "enclosure"]) {
    totals[key] += record.acceptance[key];
  }
  const margin = BigInt(record.terminal) - BigInt(record.g - 4) * 1_000_000n;
  if (minimum === null || margin < minimum.margin) minimum = { margin, g: record.g };
}
function decimal(value) {
  const units = BigInt(value);
  return `${units / 1_000_000n}.${(units % 1_000_000n).toString().padStart(6, "0")}`;
}
console.log(`PASS: ${records.length} consecutive girths (9 through 179).`);
console.log(`Certified ${totals.coordinates} profile coordinates:`);
console.log(`  ${totals.seeds} initial coordinates`);
console.log(`  ${totals.growthOrPrevious} basic/strip/previous-profile bounds`);
console.log(`  ${totals.enclosure} single-enclosure exclusions at saved coordinates`);
console.log(`Minimum terminal margin: ${decimal(minimum.margin)} at G=${minimum.g}.`);
console.log(`Final terminal: ${decimal(records[records.length - 1].terminal)}.`);
console.log("No trial-window search was replayed; endpoint bisections remain in the enclosure test.");
console.log("Arithmetic is shared with low.js; mathematical validity also requires the graph lemmas.");
