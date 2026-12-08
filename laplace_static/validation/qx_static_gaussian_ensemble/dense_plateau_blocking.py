#!/usr/bin/env python3
"""Compare ground-state plateau windows with a block jackknife on saved qX matrices."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys
import tempfile

import numpy as np

REFERENCE = 2
WINDOWS = ((8, 15), (7, 15), (8, 19), (9, 19))
FULL_CONFIGS = tuple(range(100, 801, 10))
RADII = tuple(range(1, 33))
BLOCK_SIZES = (1, 2, 5, 7)
TABLES = ("effective_energies.csv", "jackknife_replicates.csv")


def read_gevp_table(path, times, configs=None):
    time_index = {t: i for i, t in enumerate(times)}
    radius_index = {r: i for i, r in enumerate(RADII)}
    shape = (len(RADII), len(times))
    if configs is not None:
        config_index = {cfg: i for i, cfg in enumerate(configs)}
        shape = (len(configs), *shape)
    data = np.full(shape, np.nan)
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["method"] != "full_gevp" or row["tau_ref"] != str(REFERENCE):
                continue
            radius, tau = int(row["r_over_a"]), int(row["ratio_first"])
            if tau not in time_index:
                continue
            location = (radius_index[radius], time_index[tau])
            if configs is not None:
                location = (config_index[int(row["omitted_configuration"])], *location)
            elif row["status"] != "ok" or int(row["valid_replicates"]) != len(FULL_CONFIGS):
                raise ValueError(f"No complete GEVP result at r/a={radius}, ratio start {tau}")
            value = float(row["aE_eff"])
            if np.isfinite(data[location]) or not np.isfinite(value):
                raise ValueError(f"Duplicate or nonfinite GEVP row in {path}: {row}")
            data[location] = value
    if not np.isfinite(data).all():
        raise ValueError(f"Missing GEVP values in {path}")
    return data


def jackknife_se(values):
    delta = values - values.mean(axis=0)
    return np.sqrt((len(values) - 1) / len(values) * np.sum(delta**2, axis=0))


def plateau_weights(replicas):
    centered = replicas - replicas.mean(axis=0)
    covariance = (len(replicas) - 1) / len(replicas) * (centered.T @ centered)
    scale = np.sqrt(np.diag(covariance))
    if np.any(scale <= 0):
        raise ValueError("Nonpositive temporal variance in a selected window")
    factor = np.linalg.cholesky(covariance / np.outer(scale, scale))
    scaled_one = np.linalg.solve(factor, 1 / scale)
    weights = np.linalg.solve(factor.T, scaled_one) / scale
    return weights / weights.sum()


def block_table(matrices, blocks, gevp, times):
    count = len(matrices)
    if count % blocks:
        raise ValueError("Equal contiguous blocks require a divisible cohort size")
    averages = matrices.reshape(count // blocks, blocks, *matrices.shape[1:]).mean(axis=1)
    means = gevp.mean_and_replicas(averages)
    values = np.empty((len(means), len(RADII), len(times)))
    for i, sample in enumerate(means):
        for j, matrix in enumerate(sample):
            leading, _, _, status = gevp.principal(matrix, REFERENCE)
            if status != "ok":
                raise ValueError(f"GEVP status {status} at r/a={RADII[j]}, block replicate {i}")
            values[i, j] = gevp.log_ratios(leading)[list(times)]
    if not np.isfinite(values).all():
        raise ValueError(f"Nonfinite requested ratios at block size {blocks}")
    return values


def summarize(samples, radius_weights, cohort, configs, size, sections):
    central, replicas = samples[0], samples[1:]
    for column, radius in enumerate(RADII):
        energies, distributions = [], []
        for section, weights in zip(sections.values(), radius_weights[column]):
            energies.append(float(central[column, section] @ weights))
            distributions.append(replicas[:, column, section] @ weights)
        for (lo, hi), energy, sample in zip(sections, energies, distributions):
            row = dict(cohort=cohort, n_configurations=len(configs), block_size=size,
                       n_blocks=len(sample), r_over_a=radius, tau_ref=REFERENCE,
                       ratio_first=lo, ratio_last=hi, aE=energy, jackknife_se=jackknife_se(sample),
                       aE_minus_control=energy - energies[0],
                       paired_se_vs_control=jackknife_se(sample - distributions[0]))
            yield row, sample


def write_report(dest, collections, weights, manifest, sections):
    fits = dest / "window_blocking.csv"
    replicates = dest / "window_replicates.csv"
    with fits.open("x", newline="") as f, replicates.open("x", newline="") as g:
        tables = None
        for cohort, configs, size, values in collections:
            for row, sample in summarize(values, weights, cohort, configs, size, sections):
                if tables is None:
                    fit_rows = csv.DictWriter(f, fieldnames=list(row))
                    fit_rows.writeheader()
                    replicas = csv.writer(g)
                    replicas.writerow(("cohort", "block_size", "r_over_a", "ratio_first",
                                       "ratio_last", "omitted_first", "omitted_last", "aE"))
                    tables = fit_rows, replicas
                tables[0].writerow(row)
                tables[1].writerows(
                    (cohort, size, row["r_over_a"], row["ratio_first"], row["ratio_last"],
                     configs[i * size], configs[(i + 1) * size - 1], estimate)
                    for i, estimate in enumerate(sample)
                )
    (dest / "SUMMARY.json").write_text(json.dumps(manifest, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path.cwd())
    parser.add_argument("--input", type=Path, help="Override directory of prior dense effective-energy CSVs")
    parser.add_argument("--output", type=Path, required=True, help="New result directory")
    parser.add_argument("--extra-window", type=int, nargs=2, action="append", default=[],
                        metavar=("FIRST", "LAST"), help="Also fit this inclusive range of adjacent-ratio starts")
    args = parser.parse_args()
    output = args.output.resolve()
    if output.exists():
        parser.error("Choose a new output directory")

    validation = args.repo.resolve() / "laplace_static/validation"
    dense = validation / "qx_static_gaussian_dense"
    sparse = validation / "qx_static_gaussian_ensemble"
    sys.path[:0] = [str(dense), str(sparse)]
    import effective_energy as gevp

    if gevp.CONFIGS != FULL_CONFIGS or gevp.RADII != RADII:
        raise ValueError("Expected the validated 71-configuration, 32-distance campaign")
    for first, last in args.extra_window:
        if first <= REFERENCE or last - first < 3 or last >= gevp.TAUS[-1]:
            parser.error("Each extra window needs four or more adjacent-ratio starts in [3,31]")
    windows = tuple(dict.fromkeys((*WINDOWS, *map(tuple, args.extra_window))))
    times = sorted({t for lo, hi in windows for t in range(lo, hi + 1)})
    sections = {(lo, hi): slice(times.index(lo), times.index(hi) + 1) for lo, hi in windows}
    input_dir = args.input or dense / "results/effective_energy_full71"
    central = read_gevp_table(input_dir / TABLES[0], times)
    replicas = read_gevp_table(input_dir / TABLES[1], times, FULL_CONFIGS)
    print("Loading and checking all dense-radius correlator receipts", flush=True)
    matrices, _ = gevp.load_cohort()
    full = block_table(matrices, 1, gevp, times)
    np.testing.assert_allclose(full[0], central, rtol=2e-9, atol=5e-12)
    np.testing.assert_allclose(full[1:], replicas, rtol=2e-9, atol=5e-12)
    print("Reproduced full-cohort GEVP controls and delete-one ratios", flush=True)
    weights = [
        [plateau_weights(full[1:, col, section]) for section in sections.values()]
        for col in range(len(RADII))
    ]

    common = FULL_CONFIGS[:-1]
    manifest = {
        "radii": RADII, "tau_ref": REFERENCE, "windows": windows,
        "baseline_window": WINDOWS[0], "block_sizes": BLOCK_SIZES,
        "cohorts": {"full71": FULL_CONFIGS, "common70": common},
        "input_sha256": {name: hashlib.sha256((input_dir / name).read_bytes()).hexdigest()
                         for name in TABLES},
        "window_weights": "Fixed correlated weights estimated from the full 71-configuration replicas",
        "blocking": "Equal contiguous groups in configuration order on common70. Re-solve the GEVP after deleting each group.",
    }

    def analyses():
        yield "full71", FULL_CONFIGS, 1, full
        for size in BLOCK_SIZES:
            print(f"Blocking the same 70 configurations at size {size}", flush=True)
            yield "common70", common, size, block_table(matrices[:-1], size, gevp, times)

    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".dense-blocking.", dir=output.parent) as temp:
        dest = Path(temp) / "result"
        dest.mkdir()
        write_report(dest, analyses(), weights, manifest, sections)
        dest.rename(output)
    print(f"Wrote dense plateau blocking results to {output}")


if __name__ == "__main__":
    main()
