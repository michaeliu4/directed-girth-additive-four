"use strict";

const assert = require("assert/strict");
const fs = require("fs");
const path = require("path");
const { validateProfiles } = require("./low.js");
const fixture = process.argv[2] || path.join(__dirname, "lower-profiles.json");
const baseline = JSON.parse(fs.readFileSync(fixture, "utf8"));
assert.throws(() => validateProfiles(null), /must be an array/);
assert.throws(() => validateProfiles(undefined), /must be an array/);
const records = validateProfiles(baseline);
assert.equal(records.length, 171);
assert.equal(records.reduce((sum, r) => sum + r.profile.length, 0), 8165);
for (const [key, expected] of [["seeds", 342], ["growthOrPrevious", 514], ["enclosure", 7309]]) {
  assert.equal(records.reduce((sum, r) => sum + r.acceptance[key], 0), expected);
}
for (const r of records) {
  assert.equal(r.cells, r.acceptance.enclosure);
  assert.equal(r.profile.length, r.acceptance.seeds + r.acceptance.growthOrPrevious + r.acceptance.enclosure);
  assert.deepEqual(r.profile, baseline[r.g - 9].profile);
}
console.log("PASS: all 171 records, original coordinates, and exact 342/514/7309 acceptance counts.");
const cases = [
  ["missing record", data => data.pop(), /exactly the consecutive/],
  ["nonconsecutive girth", data => data[0].g = 10, /consecutive and ordered/],
  ["incorrect seed", data => data[0].seed++, /seed disagrees/],
  ["incorrect terminal", data => data[0].terminal++, /terminal disagrees/],
  ["noninteger coordinate", data => data[0].profile[2] += 0.5, /integer entries/],
  ["incorrect initial coordinate", data => data[0].profile[0] = 1, /initial coordinates/],
  ["inflated early coordinate", data => data[0].profile[2] = 2_000_000, /Early coordinate/],
  ["inflated enclosure coordinate", data => data[2].profile[5] = data[2].seed - 1, /not certified at G=11, radius=5/],
  ["strict tau gate", data => data[2].profile[5] = data[2].seed, /z < tau/],
];
for (const [name, mutate, expected] of cases) {
  const data = JSON.parse(JSON.stringify(baseline));
  mutate(data);
  assert.throws(() => validateProfiles(data), expected, name);
  console.log(`PASS: rejected ${name}.`);
}
