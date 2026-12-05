#!/usr/bin/env python3
"""Solve the full-matrix GEVP on the qX mean and each jackknife replicate."""
import argparse
import csv
from pathlib import Path
import tempfile

import numpy as np

from campaign import RESULTS, checked
from ensemble_inputs import CONFIGS, PROFILES, RADII, TAUS

REFERENCES = (0, 2, 4, 6)
METRIC_FLOOR = 1e-10


def load_cohort():
    records = [checked(cfg) for cfg in CONFIGS]
    missing = [cfg for cfg, record in zip(CONFIGS, records) if record is None]
    if missing:
        raise ValueError("Full-cohort analysis awaits configurations: " + ", ".join(map(str, missing)))
    if len({rec["build_sha256"] for rec in records}) != 1:
        raise ValueError("Results use different scanner builds")

    shape = len(CONFIGS), len(RADII), len(TAUS)
    matrix = np.full((*shape, len(PROFILES), len(PROFILES)), np.nan, complex)
    flat = np.full(shape, np.nan, complex)
    radii = {r: i for i, r in enumerate(RADII)}
    profiles = {name: i for i, name in enumerate(PROFILES)}
    for i, cfg in enumerate(CONFIGS):
        with (RESULTS/("n%d" % cfg)/"correlators.csv").open(newline="") as f:
            for row in csv.DictReader(f):
                if row["axis"] != "-1":
                    continue
                r, t = radii[int(row["R"])], int(row["tau"])
                if int(row["cfg"]) != cfg or row["Nv"] != "100" or t not in TAUS:
                    raise ValueError("Axis-average row identity mismatch")
                value = complex(float(row["re"]), float(row["im"]))
                if row["src"] == row["sink"] == "flat":
                    target, key = flat, (i,r,t)
                else:
                    target, key = matrix, (i,r,t,profiles[row["sink"]],profiles[row["src"]])
                if np.isfinite(target[key]):
                    raise ValueError("Duplicate axis-average row")
                target[key] = value
    if not (np.isfinite(matrix).all() and np.isfinite(flat).all()):
        raise ValueError("Missing or nonfinite axis-average row")
    return matrix, flat


def hermitian(matrices):
    return (matrices + matrices.swapaxes(-1,-2).conj())/2


def log_ratios(series):
    good = np.isfinite(series) & (series > 0)
    pairs = good[:-1] & good[1:]
    energies = np.full(len(series)-1, np.nan)
    energies[pairs] = np.log(series[:-1][pairs]) - np.log(series[1:][pairs])
    return energies


def gevp_basis(matrix, ref):
    """Return the whitened matrices and the map into the original basis."""
    diag = np.diag(matrix[0]).real
    if np.any(diag <= 0):
        return None, None, np.nan, "nonpositive_equal_time_diagonal"
    scale = np.sqrt(diag)
    norm = hermitian(matrix / np.outer(scale,scale))
    eigenvalues, vectors = np.linalg.eigh(norm[ref])
    if eigenvalues[0] <= 0:
        return None, None, np.nan, "indefinite_reference_metric"
    condition = eigenvalues[-1]/eigenvalues[0]
    if eigenvalues[0] <= METRIC_FLOOR*eigenvalues[-1]:
        return None, None, condition, "near_singular_reference_metric"
    whiten = vectors/np.sqrt(eigenvalues)
    later = hermitian(whiten.conj().T @ norm[ref+1:] @ whiten)
    return later, whiten / scale[:, None], condition, "ok"


def whitened_gevp(matrix, ref):
    """Whiten the full basis using the same reference metric at every separation."""
    later, _, condition, status = gevp_basis(matrix, ref)
    return later, condition, status


def leading_principal(later, ref):
    spectrum = np.linalg.eigvalsh(later)
    leading = np.full(ref+1+len(later), np.nan)
    gap = np.full_like(leading, np.nan)
    leading[ref+1:] = spectrum[:,-1]
    gap[ref+1:] = (spectrum[:,-1]-spectrum[:,-2])/np.maximum(np.abs(spectrum[:,-1]), np.finfo(float).tiny)
    # At the reference the principal values are one, and degenerate.
    leading[ref] = 1.
    return leading, gap


def principal(matrix, ref):
    """Return the largest principal correlator and gap at each separation."""
    later, condition, status = whitened_gevp(matrix, ref)
    if later is None:
        return np.full(len(matrix), np.nan), np.full(len(matrix), np.nan), condition, status
    leading, gap = leading_principal(later, ref)
    return leading, gap, condition, status


def mean_and_replicas(samples):
    total = samples.sum(axis=0)
    return [total/len(samples), *((total-samples)/(len(samples)-1))]


def number(x):
    return float(x) if np.isfinite(x) else ""


def analyze(matrices, flats, radii=RADII, references=REFERENCES):
    methods = [("flat", None)] + [("full_gevp", ref) for ref in references]
    for i, radius in enumerate(radii):
        matrices_at_r = mean_and_replicas(matrices[:,i])
        flats_at_r = mean_and_replicas(flats[:,i])
        for method, ref in methods:
            status = "ok"
            if method == "flat":
                estimates = np.asarray([log_ratios(values.real) for values in flats_at_r])
                leading = flats_at_r[0].real
                gap = np.full(len(leading), np.nan)
                condition = np.nan
            else:
                solutions = [principal(value,ref) for value in matrices_at_r]
                estimates = np.asarray([log_ratios(solution[0]) for solution in solutions])
                leading, gap, condition, status = solutions[0]
            n = len(estimates)-1
            for t, central in enumerate(estimates[0]):
                samples = estimates[1:,t]
                valid = np.count_nonzero(np.isfinite(samples))
                se = np.sqrt((n-1)/n*np.sum((samples-samples.mean())**2)) if valid == n else np.nan
                if status != "ok":
                    reason = status
                elif ref is not None and t < ref:
                    reason = "before_reference"
                elif not np.isfinite(central):
                    reason = "nonpositive_mean_pair"
                elif valid < n:
                    reason = "invalid_jackknife_pairs"
                else:
                    reason = "ok"
                yield dict(r_over_a=radius, method=method, tau_ref=ref, ratio_first=t,
                           ratio_last=t+1, aE_eff=number(central), jackknife_se=number(se),
                           valid_replicates=valid, total_replicates=n, status=reason,
                           mean_value=number(leading[t]), mean_next=number(leading[t+1]),
                           leading_relative_gap=number(gap[t]), metric_condition=number(condition)), samples


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="New directory for the analysis CSVs")
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a new output directory")
    matrices, flats = load_cohort()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".energies.",dir=str(args.output.parent)) as tmp:
        dest = Path(tmp)/"data"
        dest.mkdir()
        with (dest/"effective_energies.csv").open("x",newline="") as f, (dest/"jackknife_replicates.csv").open("x",newline="") as g:
            replicas = csv.writer(g)
            replicas.writerow(("r_over_a","method","tau_ref","ratio_first","omitted_configuration","aE_eff"))
            writer = None
            for row, samples in analyze(matrices, flats):
                if writer is None:
                    writer = csv.DictWriter(f, fieldnames=row)
                    writer.writeheader()
                writer.writerow(row)
                replicas.writerows((row["r_over_a"],row["method"],row["tau_ref"],row["ratio_first"],cfg,number(value))
                                   for cfg, value in zip(CONFIGS,samples))
        dest.rename(args.output)
    print("Wrote full-cohort effective energies and leave-one-configuration-out replicas:", args.output)


if __name__ == "__main__":
    main()
