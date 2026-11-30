#!/usr/bin/env python3
"""Extract the joint radial jackknife covariance of qX GEVP plateau fits."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
PUBLISHED = HERE / "published"
WINDOWS = ((8, 15), (9, 16), (10, 17))

sys.path.insert(0, str(HERE.parents[1] / "analysis/qx_radius_plateaus_71configs"))
try:
    from statistics_tools import whiten
finally:
    sys.path.pop(0)


def load_energies(baseline, jackknife, radii, configs, times, reference):
    keys = [(r, t) for r in radii for t in times]
    point = {}
    with baseline.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["method"] != "full_gevp" or int(row["tau_ref"]) != reference:
                continue
            key = int(row["r_over_a"]), int(row["ratio_first"])
            if key not in keys:
                continue
            if (key in point or int(row["ratio_last"]) != key[1]+1 or row["status"] != "ok"
                    or int(row["valid_replicates"]) != len(configs)
                    or int(row["total_replicates"]) != len(configs)):
                raise ValueError(f"Invalid or duplicate full-cohort estimate at {key}")
            point[key] = float(row["aE_eff"]), float(row["jackknife_se"])
    values = {k: {} for k in keys}
    with jackknife.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["method"] != "full_gevp" or int(row["tau_ref"]) != reference:
                continue
            key = int(row["r_over_a"]), int(row["ratio_first"])
            if key not in values:
                continue
            omitted = int(row["omitted_configuration"])
            if omitted in values[key]:
                raise ValueError(f"Duplicate omitted configuration {omitted} at {key}")
            values[key][omitted] = float(row["aE_eff"])
    if set(point) != set(keys) or any(set(values[k]) != set(configs) for k in keys):
        raise ValueError("Incomplete fit support or unmatched omitted configurations")
    central, se = np.asarray([point[k] for k in keys]).reshape(len(radii), len(times), 2).transpose(2, 0, 1)
    replicas = np.asarray([[values[k][cfg] for k in keys] for cfg in configs])
    replicas = replicas.reshape(len(configs), len(radii), len(times))
    centered = replicas - replicas.mean(axis=0)
    reconstructed = np.sqrt((len(configs)-1)/len(configs) * np.sum(centered**2, axis=0))
    if not np.isfinite(central).all() or not np.isfinite(replicas).all():
        raise ValueError("Nonfinite plateau data")
    np.testing.assert_allclose(reconstructed, se, rtol=2e-8, atol=2e-11)
    return central, replicas


def jackknife_cov(replicas):
    centered = replicas - replicas.mean(axis=0)
    return (len(replicas)-1)/len(replicas) * (centered.T @ centered)


def constant_fit(y, replicas):
    solve = whiten(jackknife_cov(replicas))
    one = np.ones(len(y))
    w = solve(one)
    w /= one @ w
    value = y @ w
    residual = y - value
    return value, replicas @ w, residual @ solve(residual)


def analyze(central, replicas, radii, times, published):
    checks = {}
    with published.open(newline="") as stream:
        for row in csv.DictReader(stream):
            key = tuple(int(row[k]) for k in ("r_over_a", "ratio_first", "ratio_last"))
            if key[1:] in WINDOWS:
                if key in checks or row["time_dependent_status"] != "ok":
                    raise ValueError(f"Invalid or duplicate published plateau {key}")
                checks[key] = [float(row[k]) for k in ("time_dependent_aE", "time_dependent_se", "time_dependent_chi2")]
    results = {}
    for first, last in WINDOWS:
        indices = slice(times.index(first), times.index(last)+1)
        fits = [constant_fit(y[indices], replicas[:, i, indices]) for i, y in enumerate(central)]
        energy, samples, statistic = zip(*fits)
        samples = np.stack(samples, axis=1)
        cov = jackknife_cov(samples)
        # All radii are paired by their common omitted configuration.
        np.linalg.cholesky(cov)
        error = np.sqrt(np.diag(cov))
        expected = [checks[r, first, last] for r in radii]
        np.testing.assert_allclose(np.column_stack([energy, error, statistic]), expected,
                                   rtol=2e-8, atol=2e-11)
        results[first, last] = (np.array(energy), samples, cov, np.array(statistic))
    return results


def benchmark(radii, energy, cov, path):
    raw = np.loadtxt(path, ndmin=2)
    if (raw.shape[1] != 3 or not np.isfinite(raw).all() or np.any(raw[:, 2] <= 0)
            or len(np.unique(raw[:, 0])) != len(raw)):
        raise ValueError("Expected distinct finite radii, reference energies and positive errors")
    lookup = {r: (aV, se) for r, aV, se in raw}
    indices = [i for i, r in enumerate(radii) if r in lookup]
    common = [radii[i] for i in indices]
    if len(common) < 2:
        raise ValueError("Need at least two matched radii")
    ref, ref_se = np.asarray([lookup[r] for r in common]).T
    residual = energy[indices] - ref
    joint = cov[np.ix_(indices, indices)]
    one = np.ones(len(common))
    output = {}
    for label, covariance in (("conditional_exact_reference", joint),
                              ("independent_diagonal_reference_sensitivity", joint + np.diag(ref_se**2))):
        solve = whiten(covariance)
        inverse_one = solve(one)
        information = one @ inverse_one
        shift = float(residual @ inverse_one / information)
        centered = residual - shift
        q_raw = float(residual @ solve(residual))
        q_shape = float(centered @ solve(centered))
        output[label] = dict(offset=shift, offset_se=float(1/np.sqrt(information)),
                             chi2_zero_offset=q_raw, dof_zero_offset=len(common),
                             p_zero_offset=float(chi2.sf(q_raw, len(common))),
                             chi2_free_offset=q_shape, dof_free_offset=len(common)-1,
                             p_free_offset=float(chi2.sf(q_shape, len(common)-1)))
    error = np.sqrt(np.diag(joint))
    rows = zip(common, energy[indices], error, ref, ref_se, residual)
    return common, output, list(rows)


def write_csv(path, header, rows):
    with path.open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jackknife", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True, help="New output directory")
    parser.add_argument("--reference", type=Path, help="Optional three-column qX benchmark")
    args = parser.parse_args()
    published = PUBLISHED / "fixed_projection_ref2_train8"
    metadata = json.loads((published / "SUMMARY.json").read_text())
    radii, configs = metadata["radii"], metadata["configurations"]
    reference = metadata["reference_separation"]
    times = list(range(min(a for a, _ in WINDOWS), max(b for _, b in WINDOWS)+1))
    baseline = PUBLISHED / "effective_energy_full71/effective_energies.csv"
    baseline_sha = hashlib.sha256(baseline.read_bytes()).hexdigest()
    if baseline_sha != metadata["baseline_sha256"]:
        raise ValueError("Full-cohort baseline checksum differs from the published receipt")
    central, samples = load_energies(baseline, args.jackknife, radii, configs, times, reference)
    fits = analyze(central, samples, radii, times, published / "window_comparison.csv")
    _, replicas, cov, _ = fits[WINDOWS[0]]
    comparisons = {}
    if args.reference:
        for window, (estimates, _, matrix, _) in fits.items():
            comparisons[window] = benchmark(radii, estimates, matrix, args.reference)

    args.output.mkdir(parents=True)
    rows = []
    for (first, last), (estimates, _, matrix, stat) in fits.items():
        errors = np.sqrt(np.diag(matrix))
        p = chi2.sf(stat, last-first)
        rows.extend(zip(radii, [first]*len(radii), [last]*len(radii), estimates,
                        errors, stat, [last-first]*len(radii), p))
    write_csv(args.output / "radial_estimates.csv",
              ("r_over_a", "ratio_first", "ratio_last", "aE", "jackknife_se", "chi2", "dof", "p_gaussian_approx"), rows)
    columns = [f"r{radius}" for radius in radii]
    write_csv(args.output / "radial_covariance.csv", ["r_over_a", *columns],
              ([r, *row] for r, row in zip(radii, cov)))
    write_csv(args.output / "radial_jackknife.csv", ["omitted_configuration", *columns],
              ([cfg, *row] for cfg, row in zip(configs, replicas)))
    summary = dict(estimator="time-dependent full Gaussian GEVP", source_time=metadata["source_time"],
                   Nv=metadata["Nv"], profiles=metadata["profiles"], mu=metadata["mu"],
                   widths=metadata["widths"], reference_separation=reference,
                   primary_ratio_start_window=WINDOWS[0], window_sensitivity=WINDOWS[1:],
                   configurations=configs, radii=radii, covariance_condition_2=float(np.linalg.cond(cov)),
                   baseline_sha256=baseline_sha,
                   jackknife_sha256=hashlib.sha256(args.jackknife.read_bytes()).hexdigest(),
                   fit="fixed GLS weights per radius, paired delete-one radial covariance")
    (args.output / "SUMMARY.json").write_text(json.dumps(summary, indent=2) + "\n")
    if comparisons:
        common, _, comparison = comparisons[WINDOWS[0]]
        write_csv(args.output / "reference_comparison.csv",
                  ("r_over_a", "aE", "jackknife_se", "ref_aV", "ref_se", "aE_minus_ref"), comparison)
        tests = {f"{first}-{last}": item[1] for (first, last), item in comparisons.items()}
        result = dict(radii=common, tests_by_ratio_start_window=tests,
                      reference_sha256=hashlib.sha256(args.reference.read_bytes()).hexdigest())
        (args.output / "reference_tests.json").write_text(json.dumps(result, indent=2) + "\n")
    print(f"Verified {len(radii)*len(WINDOWS)} published plateau fits and wrote results to {args.output}")


if __name__ == "__main__":
    main()
