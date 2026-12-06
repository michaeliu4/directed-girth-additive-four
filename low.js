"use strict";

/**
 * Standalone exact low-horizon calculation using only the published harmonic
 * bound F = G/2. No saved profiles, external packages, or one-third reserve.
 *
 * Run: node low.js [lastGirth], with 9 <= lastGirth <= 179 (default 179).
 * Output is one JSON array. Masses and ratio bounds are integers in units 1/B.
 *
 * This extends the readable one-box checker to G=179, using only
 * eta=1/20, with depth zero and precision ten. Each trial is checked on one continuous mass enclosure.
 * No spatial subdivision, recursive region tree, or stored box table is used.
 * Integer arithmetic and trial order retain the original conventions.
 * The single eta is fixed in advance; no search over eta is performed.
 * Mathematical validity additionally requires the accompanying graph lemmas;
 * exact arithmetic alone does not establish their hypotheses.
 * The optional validateProfiles export accepts supplied coordinates using
 * these same inequalities, without replaying the trial-window search.
 */

const B = 1_000_000n;
const TRIAL_PRECISION = 10;
const MAX_GIRTH = 179;
const MAX_SAFE_BIGINT = BigInt(Number.MAX_SAFE_INTEGER);

function assert(condition, message) {
  if (!condition) throw new Error(message);
}

assert(B === 1_000_000n && B % 20n === 0n,
  "The fixed-point scale and exact eta fractions must remain unchanged");

const min = (a, b) => a < b ? a : b;
const max = (a, b) => a > b ? a : b;
const array = (length, makeEntry) =>
  Array.from({ length }, (_, index) => makeEntry(index));

function safeNumber(value) {
  assert(typeof value === "bigint" && value >= 0n && value <= MAX_SAFE_BIGINT,
    "Output conversion must preserve the exact nonnegative integer");
  return Number(value);
}

/** Ordinary induced-set growth and the capped published harmonic update. */
function basicUpdate(previous, current, tau, harmonicBound) {
  // Subtract ceil(current * B / tau), preserving the original downward bound.
  let next = current + B - (current * B + tau - 1n) / tau;
  if (current <= harmonicBound - B) {
    const harmonicNext = current
      + (harmonicBound - current) * B / (harmonicBound - previous);
    next = max(next, min(harmonicBound - B, harmonicNext));
  }
  return next;
}

function run(lastGirth, candidateRecords = null) {
  assert(Number.isSafeInteger(lastGirth) && lastGirth >= 9 && lastGirth <= MAX_GIRTH,
    "The checked range is G=9,...,179");
  if (candidateRecords !== null) {
    assert(Array.isArray(candidateRecords) && candidateRecords.length === lastGirth - 8,
      "Candidate must contain exactly the consecutive checked girths");
  }

  // Seed provenance: for G >= 3, the absence of digons gives n/r >= 2;
  // the published harmonic theorem and independent twins give T_G >= G/2.
  // These are exactly the original 1e8-scale seeds divided by 100, now written
  // directly at scale B. No imported numerical calculation is being assumed.
  const anchors = { 3: 2n * B, 4: 2n * B, 5: 5n * B / 2n,
    6: 3n * B, 7: 7n * B / 2n, 8: 4n * B };
  for (let girth = 3; girth <= 8; girth++) {
    assert(anchors[girth] === max(2n * B, BigInt(girth) * B / 2n),
      "Initial anchor differs from its elementary/published provenance");
  }

  let previousProfile = [0n, B];
  const records = [];

  for (let girth = 9; girth <= lastGirth; girth++) {
    const candidate = candidateRecords === null ? null : candidateRecords[girth - 9];
    const acceptance = { seeds: 2, growthOrPrevious: 0, enclosure: 0 };
    if (candidateRecords !== null) {
      assert(candidate && candidate.g === girth,
        "Candidate girths must be consecutive and ordered");
      assert(Array.isArray(candidate.profile)
        && candidate.profile.length === Math.floor(girth / 2) + 1
        && candidate.profile.every(value => Number.isSafeInteger(value) && value >= 0),
      "Candidate profile must have the exact length and nonnegative integer entries");
      assert(candidate.profile[0] === 0 && candidate.profile[1] === Number(B),
        "Candidate initial coordinates must be (0,B)");
    }
    const harmonicBound = BigInt(girth) * B / 2n;
    const tau = max(max(anchors[girth] || 0n, anchors[girth - 1] || 0n),
      harmonicBound);
    assert(tau > B && tau >= harmonicBound, "Invalid proved starting bound");
    if (candidate) {
      assert(candidate.seed === safeNumber(tau), "Candidate seed disagrees with causal anchors");
    }
    for (let horizon = 3; horizon < girth; horizon++) {
      assert(anchors[horizon] !== undefined,
        "Every smaller-horizon anchor must already be proved");
      anchors[horizon] = max(anchors[horizon] || 0n, 0n);
    }

    const fastGrowth = [0n];
    const slowGrowth = [0n];
    for (let length = 1; length <= girth; length++) {
      const fast = fastGrowth[length - 1];
      const slow = slowGrowth[length - 1];
      fastGrowth.push(fast + (B + fast) * B / (tau - B));
      slowGrowth.push(slow + (B - slow) * B / tau);
    }

    // Unmarked lift: L + floor(L/s) + J < G. This exact integer formula
    // selects the first forbidden auxiliary horizon. At G use only tau.
    function auxiliaryAnchor(width, returnLength) {
      const remaining = girth - 1 - returnLength;
      const cycleLength = remaining - Math.floor((remaining + 1) / (width + 1));
      const horizon = cycleLength + 1;
      return horizon === girth ? tau : (horizon >= 3 ? anchors[horizon] : 0n);
    }

    const profile = [0n, B];
    let cells = 0;
    function appendProfile(value) {
      assert(value >= profile[profile.length - 1], "Profile must stay ordered");
      profile.push(value);
    }

    for (let radius = 2; radius <= Math.floor(girth / 2); radius++) {
      const cutRadius = radius - 2;
      let lower = max(previousProfile[radius] || 0n,
        basicUpdate(profile[radius - 2], profile[radius - 1], tau, harmonicBound));

      // Scalar shortened-auxiliary updates, in the original increasing order.
      for (let width = 2; width <= radius - 1; width++) {
        const anchor = auxiliaryAnchor(width, 0);
        const current = profile[radius - 1];
        const earlier = profile[radius - 1 - width];
        if (anchor > current + B) {
          lower = max(lower, min(anchor - B,
            current + (anchor - current) * B / (anchor - earlier)));
        }
      }
      const saved = candidate ? BigInt(candidate.profile[radius]) : null;
      if (candidate && saved <= lower) {
        appendProfile(saved);
        acceptance.growthOrPrevious++;
        continue;
      }
      if (candidate) {
        assert(radius >= 5, "Early coordinate exceeds its established growth bound");
      } else if (radius < 5) {
        appendProfile(lower);
        continue;
      }

      const widths = array(cutRadius - 2, index => index + 2).concat([girth + 1]);
      const stripBases = widths.map(width =>
        width < cutRadius ? profile[cutRadius - width - 1] : 0n);
      const auxiliaryAnchors = array(girth, returnLength =>
        widths.map(width => auxiliaryAnchor(width, returnLength)));
      const shiftedTests = array(cutRadius, index => [
        auxiliaryAnchor(index + 2, 0),
        profile[cutRadius + 1 - (index + 2)] ?? 0n
      ]);

      function excludeEnclosure(vLower, vUpper, yLower, yUpper, trial) {
        const gateMass = yUpper - vLower;
        const outerMass = trial - yLower;
        const frontierMass = vUpper - profile[cutRadius - 1];

        if (outerMass >= 0n && outerMass < B) {
          for (const [anchor, earlier] of shiftedTests) {
            const gap = anchor - yUpper;
            if (gap > 0n && gap * B > outerMass * (anchor - earlier)) return true;
          }
        }
        if (gateMass <= 0n || outerMass < 0n) return false;

        const stocks = stripBases.map(base => vUpper - base);
        const harmonicCovered = gateMass < B && harmonicBound > vUpper
          ? (B - gateMass) * (harmonicBound - vUpper) / gateMass : 0n;
        let covered = harmonicCovered;

        for (let index = 0; index < widths.length; index++) {
          const gap = auxiliaryAnchors[0][index] - vUpper;
          const stock = stocks[index];
          if (gap <= 0n || stock <= B) continue;
          const denominator = gap + stock - B;
          const sum = gap + stock;
          if (gap * B > gateMass * sum || gap * B > frontierMass * denominator) {
            return true;
          }
          covered = max(covered,
            gap * gap * B * B / (2n * gateMass * denominator * sum));
          if (harmonicCovered > 0n) {
            const residual = gap * B - harmonicCovered * denominator;
            if (residual > 0n) {
              covered = max(covered, harmonicCovered
                + residual * residual / (2n * B * denominator * sum));
            }
          }
        }
        if (covered > frontierMass) return true;

        const firstReserve = tau * (B - outerMass) / B;
        if (firstReserve <= gateMass) return false;
        const allowances = [];
        const ranks = [];
        for (let length = 1, previousRank = 0n; length < girth - 2; length++) {
          const rank = min(B, (firstReserve - gateMass) * fastGrowth[length] / gateMass);
          if (rank > previousRank) ranks.push([length, rank]);
          previousRank = rank;
          if (rank === B) break;
        }
        if (!ranks.length) return false;

        function allowance(returnLength) {
          if (allowances[returnLength] !== undefined) return allowances[returnLength];
          let bound = 0n;
          for (let index = 0; index < widths.length; index++) {
            const gap = auxiliaryAnchors[returnLength][index] - vUpper;
            const stock = stocks[index];
            if (gap > 0n && stock > B) {
              bound = max(bound, gap * B / (gap + stock - B));
            }
          }
          allowances[returnLength] = min(bound, frontierMass);
          return allowances[returnLength];
        }

        // One fixed exceptional-gate allowance; no alternative eta branches.
        {
          const eta = B / 20n;
          const secondReserve = tau * (B * B - (B - eta) * gateMass) / (B * B);
          if (secondReserve <= 0n) return false;
          const maximumReturn = Math.floor((girth - 1) / 2);
          let incidence = covered * B;
          let previousRetainedRank = 0n;

          for (const [firstLength, rank] of ranks) {
            const lastSecondLength = maximumReturn - firstLength - 1;
            if (lastSecondLength < 1) break;
            let left = 0;
            let right = lastSecondLength + 1;
            while (right - left > 1) {
              const middle = (left + right) >> 1;
              if (secondReserve * slowGrowth[middle] / B
                  <= allowance(firstLength + middle + 1)) left = middle;
              else right = middle;
            }
            const bound = max(left ? secondReserve * slowGrowth[left] / B : 0n,
              right <= lastSecondLength ? allowance(firstLength + right + 1) : 0n);
            const retainedRank = max(0n, rank - 2n * eta);
            incidence += (retainedRank - previousRetainedRank) * bound;
            if (incidence > frontierMass * B) return true;
            if (!bound) break;
            previousRetainedRank = retainedRank;
          }
        }
        return false;
      }

      /** No-deletion strip envelope for the next mass after a given ball. */
      function stripEnvelope(ballMass, radiusIndex) {
        let lowerBound = ballMass;
        for (let width = 2; width <= radiusIndex; width++) {
          const anchor = auxiliaryAnchor(width, 0);
          if (anchor > ballMass + B) {
            lowerBound = max(lowerBound, min(anchor - B,
              ballMass + (anchor - ballMass) * B
                / (anchor - profile[radiusIndex - width])));
          }
        }
        return lowerBound;
      }

      function excludes(trial) {
        assert(trial < tau, "Every tested next-ball bound must satisfy z < tau");

        // Invert necessary growth bounds to enclose all feasible V and Y.
        // This bisection locates an upper endpoint; it does not subdivide the
        // two-dimensional mass enclosure or sample possible graph masses.
        function upperEdge(lowerEdge, propagatedValue) {
          let upper = trial;
          while (upper - lowerEdge > 2n) {
            const middle = (lowerEdge + upper) / 2n;
            if (propagatedValue(middle) > trial) upper = middle;
            else lowerEdge = middle;
          }
          return upper;
        }

        const vLower = profile[cutRadius];
        const initialYLower = profile[cutRadius + 1];
        function nextMassLower(candidateV) {
          return max(initialYLower, max(stripEnvelope(candidateV, cutRadius),
            basicUpdate(profile[cutRadius - 1], candidateV, tau, harmonicBound)));
        }
        const vUpper = upperEdge(vLower, candidateV => max(
          stripEnvelope(nextMassLower(candidateV), cutRadius + 1),
          basicUpdate(candidateV, nextMassLower(candidateV), tau, harmonicBound)));
        const yUpper = upperEdge(initialYLower, candidateY => max(
          stripEnvelope(candidateY, cutRadius + 1),
          basicUpdate(vLower, candidateY, tau, harmonicBound)));

        // Exactly one continuous enclosure is examined for each trial.
        // Apply the no-deletion envelope to both Y(V) and Z(Y).
        cells++;
        const yLower = max(initialYLower, max(stripEnvelope(vLower, cutRadius),
          basicUpdate(profile[cutRadius - 1], vLower, tau, harmonicBound)));
        if (yLower > yUpper || max(stripEnvelope(yLower, cutRadius + 1),
          basicUpdate(vLower, yLower, tau, harmonicBound)) > trial) return true;
        return excludeEnclosure(vLower, vUpper, yLower, yUpper, trial);
      }

      if (candidate) {
        assert(excludes(saved), `Saved coordinate not certified at G=${girth}, radius=${radius}`);
        appendProfile(saved);
        acceptance.enclosure++;
        continue;
      }

      let upper = max(lower, min(tau - 1n,
        min(lower + B / 2n, profile[radius - 1] + B + B / 50n)));
      for (let step = 0; step < TRIAL_PRECISION; step++) {
        const trial = (lower + upper) / 2n;
        if (trial <= lower) break;
        if (excludes(trial)) lower = trial;
        else upper = trial;
      }
      appendProfile(lower);
    }

    const terminal = profile[Math.floor(girth / 2)] + profile[Math.floor((girth - 1) / 2)];
    if (candidate) {
      assert(candidate.terminal === safeNumber(terminal),
        "Candidate terminal disagrees with its profile");
    }
    anchors[girth] = max(tau, terminal);
    previousProfile = profile;
    assert(Number.isSafeInteger(cells), "One-box trial count must remain exactly representable");
    records.push({ g: girth, seed: safeNumber(tau), terminal: safeNumber(terminal),
      profile: profile.map(safeNumber), cells });
    if (candidate) records[records.length - 1].acceptance = acceptance;
    if (anchors[girth] < BigInt(girth - 4) * B) break;
  }

  assert(records.length === lastGirth - 8
    && records.every(record => BigInt(record.terminal) >= BigInt(record.g - 4) * B),
  "Sequential horizon coverage failed");
  return records;
}

function calculate(lastGirth = MAX_GIRTH) {
  return run(lastGirth);
}

function validateProfiles(candidateRecords) {
  assert(Array.isArray(candidateRecords), "Candidate profiles must be an array");
  return run(MAX_GIRTH, candidateRecords);
}

if (require.main === module) {
  const lastGirth = process.argv[2] === undefined ? MAX_GIRTH : Number(process.argv[2]);
  process.stdout.write(JSON.stringify(calculate(lastGirth)) + "\n");
}

module.exports = { calculate, validateProfiles };
