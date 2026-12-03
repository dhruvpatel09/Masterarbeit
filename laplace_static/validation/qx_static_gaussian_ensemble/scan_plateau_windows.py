#!/usr/bin/env python3
"""Fit constant windows to measured qX energies and aligned jackknife replicas.

Requires NumPy, SciPy and the plateau statistics_tools.py in Masterarbeit.
Window bounds are lower endpoints of adjacent-time effective-energy ratios.
"""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.stats import chi2


CONFIGS = tuple(range(100, 801, 10))
METHODS = (("flat", None), *(("full_gevp", ref) for ref in (0, 2, 4, 6)))
WINDOWS = tuple((a, a+n-1) for n in range(4, 9) for a in range(4, 33-n)) + ((8, 31),)
CONDITION_LIMIT = 1e12
FIELDS = ("r_over_a", "method", "tau_ref", "ratio_first", "ratio_last", "status",
          "aE", "jackknife_se", "chi2", "dof", "p_gaussian_approx", "condition_inf",
          "min_gap_at_ratio_starts", "aE_minus_flat", "paired_jackknife_se")


def key(row):
    ref = int(row["tau_ref"]) if row["tau_ref"] else None
    return int(row["r_over_a"]), row["method"], ref, int(row["ratio_first"])


def value(text):
    return float(text) if text else np.nan


def read_tables(folder, radii):
    expected = {(r, method, ref, t) for r in radii for method, ref in METHODS for t in range(32)}
    central = {}
    with (folder/"effective_energies.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            if int(row["r_over_a"]) not in radii:
                continue
            k = key(row)
            if k not in expected or k in central or int(row["ratio_last"]) != k[3]+1:
                raise ValueError("Unexpected or duplicate energy row: " + repr(k))
            if int(row["total_replicates"]) != len(CONFIGS):
                raise ValueError("Expected 71 configurations: " + repr(k))
            central[k] = row
    if set(central) != expected:
        raise ValueError("Missing energy rows: " + repr(sorted(expected - set(central))[:8]))

    replicas = {k: {} for k in expected}
    with (folder/"jackknife_replicates.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            if int(row["r_over_a"]) not in radii:
                continue
            k, cfg = key(row), int(row["omitted_configuration"])
            if k not in replicas or cfg not in CONFIGS or cfg in replicas[k]:
                raise ValueError("Unexpected or duplicate jackknife row: " + repr((k,cfg)))
            replicas[k][cfg] = value(row["aE_eff"])
    arrays = {}
    for k, by_config in replicas.items():
        if set(by_config) != set(CONFIGS):
            raise ValueError("Missing jackknife replicas: " + repr(k))
        samples = np.array([by_config[cfg] for cfg in CONFIGS])
        row = central[k]
        valid = int(np.count_nonzero(np.isfinite(samples)))
        if valid != int(row["valid_replicates"]):
            raise ValueError("Valid jackknife count mismatch: " + repr(k))
        if row["status"] == "ok":
            if valid != len(CONFIGS):
                raise ValueError("Valid energy row lacks complete jackknife replicas: " + repr(k))
            expected_se = np.sqrt((valid-1)/valid * np.sum((samples - samples.mean())**2))
            if (not np.isfinite(value(row["aE_eff"]))
                    or not np.isclose(expected_se,value(row["jackknife_se"]),rtol=1e-9,atol=1e-14)):
                raise ValueError("Pointwise jackknife error or validity mismatch: " + repr(k))
        arrays[k] = samples
    return central, arrays


def fit(y, samples, whiten, jackknife_error):
    n = len(samples)
    centered = samples-samples.mean(axis=0)
    cov = (n-1)/n * (centered.T @ centered)
    try:
        solve = whiten(cov)
        condition = float(np.linalg.cond(cov, np.inf))
    except (ValueError, np.linalg.LinAlgError):
        return {"status":"invalid_covariance"}, None
    if not np.isfinite(condition) or condition > CONDITION_LIMIT:
        return {"status":"ill_conditioned_covariance","condition_inf":condition}, None
    one = np.ones(len(y))
    weights = solve(one)
    weights /= one @ weights
    estimate = float(weights @ y)
    residual = y-estimate
    q = float(residual @ solve(residual))
    fit_replicas = samples @ weights
    dof = len(y)-1
    return {"status":"ok","aE":estimate,"jackknife_se":jackknife_error(fit_replicas),
            "chi2":q,"dof":dof,"p_gaussian_approx":float(chi2.sf(q,dof)),
            "condition_inf":condition}, fit_replicas


def scan(central, replicas, radii, whiten, jackknife_error):
    for r in radii:
        for first, last in WINDOWS:
            flat_result, flat_samples = None, None
            for method, ref in METHODS:
                row = dict(r_over_a=r, method=method, tau_ref=ref, ratio_first=first, ratio_last=last)
                if ref is not None and first <= ref:
                    yield dict(row,status="window_starts_at_or_before_reference")
                    continue
                keys = [(r,method,ref,t) for t in range(first,last+1)]
                invalid = sorted({central[k]["status"] for k in keys if central[k]["status"] != "ok"})
                if invalid:
                    yield dict(row,status="|".join(invalid))
                    continue
                y = np.array([value(central[k]["aE_eff"]) for k in keys])
                sample_energies = np.column_stack([replicas[k] for k in keys])
                result, fit_samples = fit(y,sample_energies,whiten,jackknife_error)
                row.update(result)
                if method == "flat":
                    flat_result, flat_samples = result, fit_samples
                else:
                    gaps = np.array([value(central[k]["leading_relative_gap"]) for k in keys])
                    if np.isfinite(gaps).all():
                        row["min_gap_at_ratio_starts"] = float(gaps.min())
                    if fit_samples is not None and flat_samples is not None:
                        row["aE_minus_flat"] = result["aE"] - flat_result["aE"]
                        row["paired_jackknife_se"] = jackknife_error(fit_samples-flat_samples)
                yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="directory containing both ensemble CSVs")
    parser.add_argument("--output", type=Path, required=True, help="new window catalogue CSV")
    parser.add_argument("--repo", type=Path, default=Path.cwd(), help="Masterarbeit checkout")
    parser.add_argument("--radii", type=int, nargs="+", default=[23,24,25])
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a new output CSV")
    radii = tuple(dict.fromkeys(args.radii))
    tools = args.repo.resolve()/"laplace_static/analysis/qx_radius_plateaus_71configs"
    sys.path.insert(0,str(tools))
    from statistics_tools import jackknife_error, whiten

    data, replicas = read_tables(args.input,radii)
    rows = list(scan(data,replicas,radii,whiten,jackknife_error))
    with args.output.open("x",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    print("Wrote %d window rows, %d with defined correlated fits: %s" %
          (len(rows),sum(r["status"] == "ok" for r in rows),args.output))


if __name__ == "__main__":
    main()
