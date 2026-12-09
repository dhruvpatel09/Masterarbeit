#!/usr/bin/env python3
"""Form connected midpoint profiles with a fixed-vector jackknife."""
import argparse
import csv
import math
from pathlib import Path
import tempfile

from ensemble import CONFIGS, OFFSETS, RESULTS, validate_result
from measure import SOURCES, pilot

FIELDS = ("L_RE", "E2", "LE2_RE", "B2", "LB2_RE")
KEYS = tuple((axis, du, dv) for axis in pilot.AXES for du, dv in OFFSETS)


def load_primaries(path):
    rows = {}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            key = tuple(int(row[k]) for k in ("axis", "du", "dv"))
            values = tuple(float(row[field]) for field in FIELDS)
            if (key in rows or int(row["Nsrc"]) != SOURCES * (3 if key[0] == -1 else 1)
                    or not all(map(math.isfinite, values))):
                raise ValueError(f"Invalid primary row in {path}")
            rows[key] = values
    if rows.keys() != set(KEYS):
        raise ValueError(f"Incomplete midpoint plane in {path}")
    return rows


def connected(totals, count):
    loop, electric, loop_electric, magnetic, loop_magnetic = totals
    if loop <= 0:
        raise ValueError("Nonpositive mean real loop in the full or delete-one sample")
    e2 = loop_electric / loop - electric / count
    b2 = loop_magnetic / loop - magnetic / count
    return e2, b2, e2+b2


def profile(values):
    count = len(values)
    totals = tuple(math.fsum(component) for component in zip(*values))
    full = connected(totals, count)
    omitted = [connected(tuple(t-v for t, v in zip(totals, row)), count-1) for row in values]
    errors = []
    for samples in zip(*omitted):
        mean = math.fsum(samples) / count
        errors.append(math.sqrt((count-1)/count * math.fsum((x-mean)**2 for x in samples)))
    return full, errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("configs", type=int, nargs="+", choices=CONFIGS, metavar="CONFIG")
    parser.add_argument("--output", required=True, type=Path, help="New analysis directory")
    args = parser.parse_args()
    if len(set(args.configs)) != len(args.configs) or len(args.configs) < 2:
        parser.error("choose at least two distinct configurations")
    if args.output.exists():
        parser.error("choose a new output directory")

    configs = sorted(args.configs)
    summaries = [validate_result(cfg) for cfg in configs]
    anchors = {summary["anchor_sha256"] for summary in summaries}
    if len(anchors) != 1:
        raise ValueError("Selected configurations use different frozen vectors")
    tables = [load_primaries(RESULTS / f"n{cfg}" / "midpoint_primaries.csv") for cfg in configs]
    rows = []
    for key in KEYS:
        full, se = profile([table[key] for table in tables])
        rows.append(dict(axis=key[0], du=key[1], dv=key[2], configurations=len(configs),
                         connected_E2=full[0], se_E2=se[0], connected_B2=full[1], se_B2=se[1],
                         connected_S_TL=full[2], se_S_TL=se[2]))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".profile.", dir=str(args.output.parent)) as tmp:
        stage = Path(tmp) / "profile"
        stage.mkdir()
        pilot.study.csv_write(stage / "connected_profiles.csv", rows)
        pilot.study.write(stage / "SUMMARY.json", dict(
            configurations=configs, anchor_sha256=anchors.pop(),
            inputs={str(cfg): summary["csv_sha256"] for cfg, summary in zip(configs, summaries)},
            estimator="mean(Re(L O)) / mean(Re(L)) - mean(O)",
            errors="Paired delete-one configuration jackknife conditional on the frozen vector",
            action="S_TL = E2 + B2; no extra factor of one half",
            autocorrelation_correction=False, rows=len(rows)))
        stage.rename(args.output)
    print(f"Wrote connected midpoint profiles for {len(configs)} configurations to {args.output}")


if __name__ == "__main__":
    main()
