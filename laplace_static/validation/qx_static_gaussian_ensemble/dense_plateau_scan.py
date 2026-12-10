#!/usr/bin/env python3
"""Scan correlated ground-state plateau windows at all 32 qX separations."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

RADII = tuple(range(1, 33))
REFERENCE = 2
BASELINE = (8, 15)
FIRST_START = REFERENCE + 1
LAST_START = 31
MIN_RATIOS = 4
WINDOWS = tuple((lo, hi) for lo in range(FIRST_START, LAST_START - MIN_RATIOS + 2)
                for hi in range(lo + MIN_RATIOS - 1, LAST_START + 1))
FIELDS = ("r_over_a", "tau_ref", "ratio_first", "ratio_last", "n_ratios",
          "status", "aE", "jackknife_se", "chi2", "dof", "p_gaussian_approx",
          "condition_inf", "max_relative_point_error", "aE_minus_8_15",
          "paired_se_vs_8_15", "max_endpoint_shift", "max_endpoint_abs_z",
          "compared_endpoints")


def scan(central, replicas, fit, whiten, jackknife_error):
    for radius in RADII:
        cache = {}
        for lo, hi in WINDOWS:
            keys = [(radius, "full_gevp", REFERENCE, t) for t in range(lo, hi + 1)]
            if any(central[k]["status"] != "ok" for k in keys):
                cache[lo, hi] = {"status": "invalid_log_ratio"}, None, None
                continue
            values = np.array([float(central[k]["aE_eff"]) for k in keys])
            errors = np.array([float(central[k]["jackknife_se"]) for k in keys])
            relative_error = np.divide(errors, np.abs(values), out=np.full_like(errors, np.inf),
                                       where=values != 0).max()
            result, sample = fit(values, np.column_stack([replicas[k] for k in keys]),
                                 whiten, jackknife_error)
            cache[lo, hi] = result, sample, relative_error

        baseline, baseline_replica, _ = cache[BASELINE]
        for (lo, hi), (fit_result, sample, relative_error) in cache.items():
            row = dict(r_over_a=radius, tau_ref=REFERENCE, ratio_first=lo, ratio_last=hi,
                       n_ratios=hi - lo + 1, **fit_result, max_relative_point_error=relative_error)
            if sample is not None:
                if baseline_replica is not None:
                    row.update(aE_minus_8_15=fit_result["aE"] - baseline["aE"],
                               paired_se_vs_8_15=jackknife_error(sample - baseline_replica))
                shifts, significance = [], []
                for bounds in ((lo - 1, hi), (lo + 1, hi), (lo, hi - 1), (lo, hi + 1)):
                    neighbor, neighbor_sample, _ = cache.get(bounds, ({}, None, None))
                    if neighbor_sample is not None:
                        change = abs(neighbor["aE"] - fit_result["aE"])
                        error = jackknife_error(neighbor_sample - sample)
                        shifts.append(change)
                        significance.append(change / error if error > 0 else (math.inf if change else 0.0))
                row.update(compared_endpoints=len(shifts), max_endpoint_shift=max(shifts, default=None),
                           max_endpoint_abs_z=max(significance, default=None))
            yield row


def plot_scan(path, rows):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.colors import ListedColormap

    fig, axes = plt.subplots(2, 2, figsize=(9.5, 7.5), sharex=True, sharey=True,
                             constrained_layout=True)
    extent = (FIRST_START - 0.5, LAST_START + 0.5) * 2
    shape = (LAST_START - FIRST_START + 1,) * 2
    eligible = np.full(shape, np.nan)
    for lo, hi in WINDOWS:
        eligible[hi - FIRST_START, lo - FIRST_START] = 1
    for ax, radius in zip(axes.flat, (4, 12, 22, 30)):
        scores = np.full(shape, np.nan)
        for row in rows:
            if row["r_over_a"] != radius or row["status"] != "ok":
                continue
            lo, hi = row["ratio_first"], row["ratio_last"]
            error = row.get("paired_se_vs_8_15")
            if error is not None and error > 0:
                scores[hi - FIRST_START, lo - FIRST_START] = row["aE_minus_8_15"] / error
            elif (lo, hi) == BASELINE:
                scores[hi - FIRST_START, lo - FIRST_START] = 0
        ax.imshow(eligible, extent=extent, origin="lower", interpolation="nearest",
                  cmap=ListedColormap(["#dbe0e4"]), vmin=0, vmax=1)
        image = ax.imshow(scores, extent=extent, origin="lower", interpolation="nearest",
                          cmap="RdBu_r", vmin=-4, vmax=4)
        ax.plot(*BASELINE, marker="s", markeredgecolor="black", markerfacecolor="none",
                markersize=6, linestyle="none", label="[8,15] baseline")
        ax.set_title(f"r/a = {radius}")
        ax.set_xticks((3, 8, 15, 20, 25, 31))
        ax.set_yticks((6, 10, 15, 20, 25, 31))
    for ax in axes[-1]:
        ax.set_xlabel("First ratio start")
    for ax in axes[:, 0]:
        ax.set_ylabel("Last ratio start")
    axes[0, 0].legend(loc="lower right", frameon=False)
    fig.suptitle("qX ground-state plateau windows\nGrey cells have no paired estimate")
    fig.colorbar(image, ax=axes.ravel().tolist(), extend="both", shrink=0.8,
                 label="Energy shift from [8,15] / paired jackknife SE")
    fig.savefig(path.with_suffix(".svg"))
    fig.savefig(path.with_suffix(".png"), dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path.cwd())
    parser.add_argument("--input", type=Path, required=True, help="Directory containing the two effective-energy CSVs")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--plot", type=Path, help="Optional output stem for SVG and PNG plots at four distances")
    args = parser.parse_args()
    summary = args.output.with_suffix(".json")
    plots = [args.plot.with_suffix(ext) for ext in (".svg", ".png")] if args.plot else []
    outputs = [args.output, summary, *plots]
    if len(set(outputs)) != len(outputs) or any(path.exists() for path in outputs):
        parser.error("Choose distinct, new output paths")
    base = args.repo / "laplace_static"
    sys.path[:0] = [str(base / "validation/qx_static_gaussian_ensemble"),
                   str(base / "analysis/qx_radius_plateaus_71configs")]
    from scan_plateau_windows import fit, read_tables
    from statistics_tools import jackknife_error, whiten

    central, replicas = read_tables(args.input, RADII)
    rows = list(scan(central, replicas, fit, whiten, jackknife_error))
    with args.output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    receipt = {
        "radii": RADII, "tau_ref": REFERENCE, "baseline_window": BASELINE,
        "first_ratio_start": FIRST_START, "last_ratio_start": LAST_START,
        "min_ratios": MIN_RATIOS, "attempted_fits": len(rows),
        "status_counts": dict(Counter(row["status"] for row in rows)),
        "input_sha256": {name: hashlib.sha256((args.input / name).read_bytes()).hexdigest()
                         for name in ("effective_energies.csv", "jackknife_replicates.csv")},
    }
    summary.write_text(json.dumps(receipt, indent=2) + "\n")
    if args.plot:
        plot_scan(args.plot, rows)
    print(f"Wrote {len(rows)} window attempts to {args.output}")


if __name__ == "__main__":
    main()
