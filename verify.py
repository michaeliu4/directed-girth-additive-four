"""Replay the fixed four-region certificate. Python standard library plus Node.js."""

import csv
import json
from pathlib import Path
import shutil
import runpy
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
UNIT = 1_000_000


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def main():
    require(__debug__ and sys.flags.optimize == 0,
            "Assertions must be enabled: run python3 -I verify.py without -O.")
    # Exact rational outputs can exceed Python's default decimal digit limit.
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    node = shutil.which("node")
    require(node is not None, "Node.js with BigInt support must be on PATH.")
    print(f"Python {sys.version.split()[0]}; Node.js "
          + subprocess.check_output([node, "--version"], text=True).strip(), flush=True)

    raw = subprocess.check_output([node, str(ROOT / "low.js"), "179"], cwd=ROOT)
    rows = json.loads(raw)
    saved_rows = json.loads((ROOT / "lower-profiles.json").read_text())
    fields = {"g", "seed", "terminal", "profile", "cells"}
    require(len(rows) == len(saved_rows) == 171, "Expected 171 full lower records.")
    for row, saved_row in zip(rows, saved_rows):
        for record in (row, saved_row):
            require(set(record) == fields, "Unexpected lower record fields.")
            require(all(type(record[key]) is int for key in fields - {"profile"})
                    and isinstance(record["profile"], list)
                    and all(type(x) is int for x in record["profile"]),
                    "Lower records must contain exact integers.")
        require(row == saved_row, f"Saved lower record mismatch at G={row['g']}.")
    print("Full lower data: all 171 records and 8,165 profile coordinates match exactly.",
          flush=True)
    require([r["g"] for r in rows] == list(range(9, 180)), "Incomplete girth coverage.")
    with (ROOT / "terminal-bounds.tsv").open(newline="") as stream:
        table = csv.reader(stream, delimiter="\t")
        require(next(table) == ["G", "lower_bound_millionths"], "Unexpected TSV columns.")
        saved = [(int(g), int(bound)) for g, bound in table]
    require(saved == [(r["g"], r["terminal"]) for r in rows],
            "Portable terminal bounds differ from the regenerated profiles.")
    print("Portable TSV: all 171 terminal bounds match regenerated rows.", flush=True)
    for row in rows:
        g, profile = row["g"], row["profile"]
        require(len(profile) == g // 2 + 1, f"Profile length at G={g}.")
        require(all(type(x) is int and x >= 0 for x in profile), f"Profile values at G={g}.")
        terminal = profile[g // 2] + profile[(g - 1) // 2]
        require(terminal == row["terminal"] and terminal >= (g - 4) * UNIT,
                f"Insufficient terminal lower bound at G={g}.")
    excess, girth = min((r["terminal"] - (r["g"] - 4) * UNIT, r["g"]) for r in rows)
    require(rows[-1]["terminal"] == 175_717_782, "Unexpected terminal bound.")
    print(f"Lower: {len(rows)} girths G=9..179; "
          f"{sum(len(r['profile']) for r in rows)} profile coordinates; "
          f"{sum(r['cells'] for r in rows)} one-box trials.", flush=True)
    print("T179 >= 175717782/1000000; minimum excess over G-4 = "
          f"{excess}/1000000 at G={girth}.", flush=True)

    witness = ROOT / "certificate-A6-golden-four175.json"
    policy = json.loads(witness.read_text())
    require(policy["parameters"] == ["175", "6", "4", "2", "11", "0"]
            and len(policy["rows"]) == 4, "Unexpected upper policy.")
    subprocess.run([sys.executable, "-I", "-B", str(ROOT / "policy_checks.py"),
                    str(witness)], cwd=ROOT, check=True)
    checker = runpy.run_path(str(ROOT / "check_continuous_golden.py"))
    computed = {}
    print(witness.name, flush=True)
    require(checker["verify"](policy, results=computed), "Nonpositive incidence margin.")
    print("PASS exact scalar certificate; graph/ray interfaces remain explicit premises",
          flush=True)

    def fraction_record(value):
        return {"numerator": str(value.numerator), "denominator": str(value.denominator)}

    actual_upper = {
        "incidence_margins": [fraction_record(x) for x in computed["incidence_margins"]],
        "clock_slacks": [fraction_record(x) for x in computed["clock_slacks"]],
        "far_margin": fraction_record(computed["far_margin"]),
    }
    saved_upper = json.loads((ROOT / "upper-margins.json").read_text())
    require(len(computed["incidence_margins"]) == 4
            and len(computed["clock_slacks"]) == 8
            and actual_upper == saved_upper, "Saved exact upper output mismatch.")
    print("Full upper data: all 4 rational incidence margins, 8 clock slacks, and the "
          "far margin match exactly.", flush=True)
    print("PASS numerical replay. Graph lemmas, whole-ray monotonicity, and the "
          "least-cap join require the manuscript proof.", flush=True)


if __name__ == "__main__":
    main()
