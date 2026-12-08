#!/usr/bin/env python3
"""Review radius-specific ground-state fits and their paired uncertainties."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import tempfile

WINDOW_TABLE = Path(__file__).with_name("candidate_plateau_windows.csv")
BASELINE = (8, 15)
REFERENCE = 2


def read_windows(path, radii, last_ratio=31):
    with path.open(newline="") as stream:
        rows = [(int(row["r_over_a"]), int(row["ratio_first"]), int(row["ratio_last"]))
                for row in csv.DictReader(stream)]
    windows = {r: (first, last) for r, first, last in rows}
    if len(rows) != len(radii) or set(windows) != set(radii):
        raise ValueError("Expected exactly one window for every measured radius")
    if any(not REFERENCE < first <= last - 3 or last > last_ratio
           for first, last in windows.values()):
        raise ValueError("Windows must contain four or more measured post-reference ratios")
    return windows


def draw_stability(path, rows, radii, windows):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    fig, axes = plt.subplots(4, 3, figsize=(12, 9), constrained_layout=True)
    for radius, ax in zip(radii, axes.flat):
        chosen = windows[radius]
        ax.axhline(0, color="0.7", lw=0.8)
        for offset, (label, color, marker) in enumerate(
                (("Vary first ratio", "#006C71", "o"), ("Vary last ratio", "#B25332", "s"))):
            points = [r for r in rows if r["r_over_a"] == radius and r["scan"] == label]
            for accepted, face in ((True, color), (False, "white")):
                group = [row for row in points if (row["p_gaussian_approx"] >= 0.05) == accepted]
                if group:
                    ax.errorbar([r["step"] + 0.14 * (offset - 0.5) for r in group],
                                [1e3 * r["aE_minus_selected"] for r in group],
                                yerr=[1e3 * r["paired_se_vs_selected"] for r in group],
                                fmt=marker, ms=4.5, color=color, mfc=face, capsize=2,
                                label=label if accepted else None)
        ax.set(title=f"r/a = {radius}    [{chosen[0]}, {chosen[1]}]",
               xticks=(-2, -1, 0, 1, 2))
    axes.flat[0].legend(fontsize=8, frameon=False)
    fig.supxlabel("Change in the chosen endpoint (lattice units)")
    fig.supylabel(r"$10^3$ × energy shift from the selected window")
    fig.suptitle("Ground-state plateau stability\n"
                 "Paired jackknife errors · open symbols indicate approximate p < 0.05")
    fig.savefig(path)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Directory containing both energy CSVs")
    parser.add_argument("--windows", type=Path, default=WINDOW_TABLE)
    parser.add_argument("--output", type=Path, required=True, help="New output directory")
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a new output directory")

    import numpy as np
    from scipy.stats import chi2
    from radial_covariance import constant_fit, jackknife_cov, load_energies, PUBLISHED, write_csv

    provenance = json.loads((PUBLISHED / "matched_reference_ref2/SUMMARY.json").read_text())
    radial = json.loads((PUBLISHED / "fixed_projection_ref2_train8/SUMMARY.json").read_text())
    configs, radii = provenance["configurations"], radial["radii"]
    baseline, jackknife = (args.input / n for n in ("effective_energies.csv", "jackknife_replicates.csv"))
    for path, key in ((baseline, "baseline_sha256"), (jackknife, "jackknife_sha256")):
        if hashlib.sha256(path.read_bytes()).hexdigest() != provenance[key]:
            raise ValueError(f"{path} differs from the recorded 12-distance input")
    windows = read_windows(args.windows, radii)
    starts = tuple(range(3, 32))
    central, replicas = load_energies(baseline, jackknife, radii, configs, starts, REFERENCE)

    selected, selected_samples, shifts, stability = [], [], [], []
    for i, radius in enumerate(radii):
        first, last = windows[radius]

        def fitted(lo, hi):
            indices = slice(starts.index(lo), starts.index(hi) + 1)
            return constant_fit(central[i, indices], replicas[:, i, indices])

        def se(sample):
            return np.sqrt(jackknife_cov(sample[:, None])[0, 0])

        value, samples, stat = fitted(first, last)
        control, control_samples, _ = fitted(*BASELINE)
        selected.append((radius, first, last, value, se(samples), stat, last - first,
                         chi2.sf(stat, last - first), value - control, se(samples - control_samples)))
        selected_samples.append(samples)
        shifts.append(samples - control_samples)
        for axis, label in enumerate(("Vary first ratio", "Vary last ratio")):
            for step in (-2, -1, 1, 2):
                lo, hi = (first + step, last) if axis == 0 else (first, last + step)
                if lo < starts[0] or hi > starts[-1] or hi - lo < 3:
                    continue
                trial, trial_samples, trial_stat = fitted(lo, hi)
                stability.append(dict(r_over_a=radius, scan=label, step=step, ratio_first=lo,
                                      ratio_last=hi, aE=trial, jackknife_se=se(trial_samples),
                                      aE_minus_selected=trial - value,
                                      paired_se_vs_selected=se(trial_samples - samples),
                                      p_gaussian_approx=chi2.sf(trial_stat, hi - lo)))

    matrix = np.column_stack(selected_samples)
    covariance = jackknife_cov(matrix)
    covariance_shift = jackknife_cov(np.column_stack(shifts))
    columns = [f"r{r}" for r in radii]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".plateaus.", dir=args.output.parent) as tmp:
        dest = Path(tmp) / "data"
        dest.mkdir()
        write_csv(dest / "selected_fits.csv",
                  ["r_over_a", "ratio_first", "ratio_last", "aE", "jackknife_se", "chi2", "dof",
                   "p_gaussian_approx", "aE_minus_8_15", "paired_se_vs_8_15"], selected)
        write_csv(dest / "fit_replicas.csv", ["omitted_configuration", *columns],
                  ((cfg, *row) for cfg, row in zip(configs, matrix)))
        for name, cov in (("radial_covariance.csv", covariance), ("shift_covariance.csv", covariance_shift)):
            write_csv(dest / name, ["r_over_a", *columns], ((r, *row) for r, row in zip(radii, cov)))
        write_csv(dest / "endpoint_stability.csv", list(stability[0]), (row.values() for row in stability))
        draw_stability(dest / "endpoint_stability.pdf", stability, radii, windows)
        (dest / "SUMMARY.json").write_text(json.dumps(
            dict(configurations=configs, reference_separation=REFERENCE, baseline_window=BASELINE,
                 baseline_sha256=provenance["baseline_sha256"], jackknife_sha256=provenance["jackknife_sha256"],
                 windows=windows, fit_errors="Unblocked delete-one jackknife with fixed GLS weights"),
            indent=2) + "\n")
        dest.rename(args.output)
    print(f"Wrote {len(selected)} plateau fits and {len(stability)} endpoint variations to {args.output}")


if __name__ == "__main__":
    main()
