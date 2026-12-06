# An additive-four bound for directed girth

This repository contains the data and code for the numerical estimates in *An additive-four bound for directed girth*. For a finite loopless simple digraph on $n$ vertices with minimum outdegree $r\ge 1$, the paper bounds the length of a shortest directed cycle by $\lfloor n/r\rfloor+4$.

[View the lower bounds for girths 9 through 179](terminal-bounds.tsv), or run the following command to reproduce both those bounds and the four large-ratio estimates using exact arithmetic.

```sh
python3 -I verify.py
```

Only Python's standard library and Node.js with BigInt support are needed. The
recorded clean replay uses Python 3.14.2 and Node.js v25.2.1. No package installation,
network access or external project files are needed. The shipped output data are
used only for comparison after the calculations have been recomputed. The command also
works from another directory when given the absolute path to `verify.py`.
Allow several minutes for the exact rational upper calculation.

`verify.py` recomputes every lower profile and compares every field of all 171
records with `lower-profiles.json`: girth, seed, terminal bound, complete profile,
and enclosure-trial count. It checks coverage and every row of
`terminal-bounds.tsv`, runs the independent post-check described below, and invokes
the upper checker with its four-region witness and assertions enabled. It compares
all four exact rational incidence margins, eight clock slacks, and the far margin
with `upper-margins.json`. It exits nonzero on failure. `replay.txt` records the
complete successful output. Its principal results
are 171 girths, 8,165 profile coordinates, 73,100 single-enclosure trials,
T179 >= 175717782/1000000, and minimum lower surplus 6576/1000000 at G=60.
The four upper incidence surpluses strictly exceed, respectively,
1664472, 20678794, 12582949, and 237373713 divided by 10^9.

`terminal-bounds.tsv` is a portable two-column table: `G` and
`lower_bound_millionths`. It lists all 171 terminal lower bounds, in order from
G=9 through G=179. Divide the second column by 1,000,000 to recover the bound.
It is an output record, never an input to the numerical lower calculation.

`policy_checks.py` independently reconstructs the policy quantities needed to
check D<qminus and beta<D/qplus strictly in all four regions. It also reconstructs
both endpoint clocks using its own exact positive-series logarithm upper bound.
For each region it requires that the floor of the minimum clock slack times 10^9
equals the corresponding value in the upper-range margin table, 103434, 40121, 128707, and 325132. It checks
that each bound is strict and prints the four results. This short post-check does
not import the original upper verifier or repeat its incidence integration.

For the full rounded recurrence, each enclosure test, and a worked example at girth 11, see the [finite verification note](FINITE-VERIFICATION.md). The optional command `node check-profiles.js` checks all recorded lower bounds directly. It uses the same arithmetic as `low.js` and skips the search that first produced the bounds.

## Data and source files

This directory is a self-contained data and code companion. Its complete inventory is:

| File | Purpose |
|---|---|
| [verify.py](verify.py) | Standalone replay entry point and exact output comparisons |
| [low.js](low.js) | Shared exact arithmetic for generating or checking lower profiles |
| [check-profiles.js](check-profiles.js) | Direct check of all saved profile coordinates |
| [test-direct-check.js](test-direct-check.js) | Direct-check regression tests |
| [FINITE-VERIFICATION.md](FINITE-VERIFICATION.md) | Exact recurrence, guards, and a worked example |
| [lower-profiles.json](lower-profiles.json) | All 171 complete lower-output records and 8,165 profile coordinates |
| [terminal-bounds.tsv](terminal-bounds.tsv) | All 171 terminal lower bounds in a portable table |
| [check_continuous_golden.py](check_continuous_golden.py) | Rational upper-certificate calculation |
| [certificate-A6-golden-four175.json](certificate-A6-golden-four175.json) | Four-region policy witness |
| [upper-margins.json](upper-margins.json) | Four exact rational incidence margins, eight clock slacks, and far margin |
| [policy_checks.py](policy_checks.py) | Independent strict-policy and endpoint-clock checks |
| [replay.txt](replay.txt) | Successful recorded replay output |
| [README.md](README.md) | Instructions, data descriptions, and scope |

Each record in `lower-profiles.json` has integer fields `g`, `seed`, `terminal`,
and `cells`, plus the integer array `profile`. The order is G=9 through G=179;
profile entries are ordered by radius starting at zero. Bounds use millionths;
`cells` counts single-enclosure trials. `seed` records the lower bound carried
into that horizon. The replay compares every field, not just terminal bounds.

Each rational in `upper-margins.json` is represented by decimal integer strings
`numerator` and `denominator`, in reduced form with a positive denominator. Incidence
margins follow witness-region order. Clock slacks follow region order, with the two
allowance endpoints in their listed order. No decimal rounding is used in these
comparisons. The output files are comparison records, never inputs to the
mathematical calculations.

## Rounding and coverage

The lower checker uses integer arithmetic at scale B=10^6. The ordinary update
subtracts a ceiling; accepted nonnegative divisions truncate downward. The
harmonic and strip updates are capped, with positive denominators on their
accepted branches. Negative reserve computations are rejected before they can
contribute. Integer index arithmetic is small, and output conversions check the
JavaScript exact-integer range. Ten trial steps select conservative improvements;
they are not decimal approximations to all possible graph masses.

Each lower trial excludes one continuous enclosure of two ball masses, using
monotone growth bounds. Coordinate bisection narrows its outer edges. Cumulative
ranks are rounded downward and charged against decreasing allowances; the required
weighted-sum comparison is by summation by parts, not by separately rounding rank
increments. The exceptional mass is exactly 2 eta=1/10, with eta=1/20. Sequential
coverage and all terminal targets are checked. These rounding directions depend
on the monotonicity and graph-to-scalar statements in the manuscript.

The upper checker parses rational strings as `Fraction`. Every decisive
comparison is rational. For x>=0 it encloses log(1+x) by the first 32 terms of
2 sum(v^(2k+1)/(2k+1)), v=x/(2+x), and the geometric tail bound
2 v^65/(65(1-v^2)). Upper log bounds enter the clocks and subtracted integral;
a lower bound enters the positive incidence term. Floats occur only in diagnostic
printing. Four rectangles cover the near parameter region; the rank allowance is
the minimum of a constant and a decreasing linear-fractional function, integrated
analytically. There is no rank grid. Its endpoint checks require the accompanying
inversion and monotonicity argument for whole-prefix coverage.

## What this replay establishes

A successful run establishes the stated finite lower numerical inequalities and
four-region scalar inequalities at T=175 for these exact files. It does not
independently prove the graph lemmas, the extension to every t>=175, or the
least-failing-cap join. Those are manuscript arguments. Numerical agreement does not certify them. The inherited upper checker uses `assert`;
run the supplied entry point, which rejects optimized Python. Do not run it with
`python -O`.
