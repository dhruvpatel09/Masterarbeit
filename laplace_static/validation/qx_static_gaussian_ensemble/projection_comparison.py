#!/usr/bin/env python3
"""Compare a fixed-vector projection with the leading time-dependent qX GEVP."""
import argparse
import csv
import hashlib
from pathlib import Path
import sys
import tempfile

import numpy as np

from effective_energy import (
    REFERENCES, leading_principal, load_cohort, log_ratios, mean_and_replicas, number,
    whitened_gevp,
)
from ensemble_inputs import CONFIGS, CUTS, HERE, MU, PROFILES, RADII, T0, TAUS, WIDTHS

sys.path.insert(0, str(HERE.parents[1] / "analysis/qx_static_matrix_71configs"))
try:
    from statistics_tools import jk_cov, jk_se, write_csv, write_json
finally:
    sys.path.pop(0)


WINDOWS = ((8, 15), (9, 16), (10, 17), (8, 31))
METHODS = ("time_dependent", "fixed")


def project(matrix, reference, training):
    later, condition, status = whitened_gevp(matrix, reference)
    if later is None:
        empty = np.full(len(matrix), np.nan)
        return (empty, empty), empty, empty, condition, status
    leading, gap = leading_principal(later, reference)
    _, vectors = np.linalg.eigh(later)
    leading_vectors = vectors[:, :, -1]
    fixed_vector = leading_vectors[training-reference-1]
    fixed = np.full(len(matrix), np.nan)
    fixed[reference] = 1.
    fixed[reference+1:] = np.einsum("i,tij,j->t", fixed_vector.conj(), later, fixed_vector).real
    overlap = np.full(len(matrix), np.nan)
    overlap[reference+1:] = np.abs(leading_vectors.conj() @ fixed_vector)**2
    return (leading, fixed), gap, overlap, condition, status


def ratio_summary(energy, metric_status):
    central, replicas = energy[0], energy[1:]
    valid = int(np.isfinite(replicas).sum())
    if metric_status != "ok":
        return central, np.nan, valid, metric_status
    if not np.isfinite(central):
        return central, np.nan, valid, "nonpositive_mean_pair"
    if valid != len(replicas):
        return central, np.nan, valid, "invalid_jackknife_pairs"
    return central, jk_se(replicas), valid, "ok"


def constant_fit(energies):
    central, replicas = energies[0], energies[1:]
    if not np.isfinite(energies).all():
        return "invalid_ratios", None
    covariance = jk_cov(replicas)
    scale = np.sqrt(np.diag(covariance))
    if np.any(scale <= 0):
        return "nonpositive_variance", None
    try:
        factor = np.linalg.cholesky(covariance / np.outer(scale, scale))
    except np.linalg.LinAlgError:
        return "nonpositive_definite_covariance", None
    whitened_one = np.linalg.solve(factor, 1 / scale)
    weight = np.linalg.solve(factor.T, whitened_one) / scale
    weight /= whitened_one @ whitened_one
    energy = float(central @ weight)
    fit_replicas = replicas @ weight
    residual = np.linalg.solve(factor, (central-energy) / scale)
    return "ok", (energy, jk_se(fit_replicas), float(residual @ residual), fit_replicas)


def compare(matrices, radii, reference, training):
    point_rows, window_rows = [], []
    for i, radius in enumerate(radii):
        samples = mean_and_replicas(matrices[:, i])
        results = [project(matrix, reference, training) for matrix in samples]
        (leading, _), gap, overlap, condition, status = results[0]
        ratios = np.array([[log_ratios(series) for series in result[0]] for result in results])
        for t in range(reference+1, len(leading)-1):
            row = dict(r_over_a=radius, ratio_first=t, ratio_last=t+1,
                       time_dependent_gap_first=number(gap[t]),
                       fixed_overlap_first=number(overlap[t]), fixed_overlap_last=number(overlap[t+1]),
                       metric_condition=number(condition))
            for k, name in enumerate(METHODS):
                energy, se, valid, flag = ratio_summary(ratios[:, k, t], status)
                row.update({name+"_aE_eff": number(energy), name+"_se": number(se),
                            name+"_valid_replicates": valid, name+"_status": flag})
            delta = ratios[:, 1, t] - ratios[:, 0, t]
            row["fixed_minus_time_dependent"] = number(delta[0])
            row["paired_se"] = number(jk_se(delta[1:])) if np.isfinite(delta).all() else ""
            point_rows.append(row)

        for first, last in WINDOWS:
            window = ratios[:, :, first:last+1]
            row = dict(r_over_a=radius, ratio_first=first, ratio_last=last, dof=last-first)
            fits = []
            for k, name in enumerate(METHODS):
                values = window[:, k]
                flag, fit = constant_fit(values) if status == "ok" else (status, None)
                row[name+"_status"] = flag
                row[name+"_usable_ratios"] = int(np.isfinite(values).all(axis=0).sum())
                row[name+"_aE"], row[name+"_se"], row[name+"_chi2"] = fit[:3] if fit else ("", "", "")
                fits.append(fit)
            row["fixed_minus_time_dependent"], row["paired_se"] = "", ""
            if all(fit is not None for fit in fits):
                dynamic_fit, fixed_fit = fits
                row["fixed_minus_time_dependent"] = fixed_fit[0] - dynamic_fit[0]
                row["paired_se"] = jk_se(fixed_fit[3] - dynamic_fit[3])
            window_rows.append(row)
    return point_rows, window_rows


def check_baseline(path, point_rows, reference):
    expected = {(row["r_over_a"], row["ratio_first"]): row for row in point_rows}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["method"] != "full_gevp" or int(row["tau_ref"]) != reference:
                continue
            t = int(row["ratio_first"])
            if t <= reference:
                continue
            key = (int(row["r_over_a"]), t)
            current = expected.pop(key, None)
            if current is None:
                raise ValueError(f"Unexpected or duplicate time-dependent baseline row {key}")
            if (current["time_dependent_status"] != row["status"]
                    or current["time_dependent_valid_replicates"] != int(row["valid_replicates"])):
                raise ValueError(f"Time-dependent status or replica count differs at {key}")
            for old_field, new_field in (("aE_eff", "time_dependent_aE_eff"), ("jackknife_se", "time_dependent_se")):
                old, new = row[old_field], current[new_field]
                if (old == "") != (new == "") or (old and not np.isclose(float(old), new, rtol=2e-8, atol=2e-11)):
                    raise ValueError(f"Time-dependent {old_field} differs at {key}")
    if expected:
        raise ValueError(f"Missing {len(expected)} time-dependent baseline rows")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="New directory for the comparison tables")
    parser.add_argument("--baseline", type=Path, help="Existing effective_energies.csv to verify")
    parser.add_argument("--reference", type=int, choices=REFERENCES, default=2)
    parser.add_argument("--training", type=int, default=8)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a new output directory")
    if args.training <= args.reference or args.training not in TAUS:
        parser.error("The training separation must be measured and later than the reference")
    matrices, _ = load_cohort()
    points, windows = compare(matrices, RADII, args.reference, args.training)
    if args.baseline is not None:
        check_baseline(args.baseline, points, args.reference)
        print(f"Verified {len(points)} time-dependent rows against the saved baseline")
    summary = dict(configurations=list(CONFIGS), source_time=T0, Nv=CUTS[0], profiles=list(PROFILES),
                   mu=MU, widths=list(WIDTHS), radii=list(RADII), measured_separations=list(TAUS),
                   reference_separation=args.reference, training_separation=args.training, windows=WINDOWS,
                   matrix_sha256=hashlib.sha256(np.ascontiguousarray(matrices, dtype="<c16")).hexdigest(),
                   baseline_sha256=(hashlib.sha256(args.baseline.read_bytes()).hexdigest()
                                    if args.baseline is not None else None),
                   jackknife="delete one configuration and recompute both GEVP estimators")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".projection.", dir=args.output.parent) as tmp:
        dest = Path(tmp) / "data"
        dest.mkdir()
        write_csv(dest / "effective_energy_comparison.csv", points)
        write_csv(dest / "window_comparison.csv", windows)
        write_json(dest / "SUMMARY.json", summary)
        dest.rename(args.output)
    print(f"Wrote {len(points)} pointwise comparisons and {len(windows)} window comparisons to {args.output}")


if __name__ == "__main__":
    main()
