#!/usr/bin/env python3
"""Propagate aligned qX plateau replicas into the radial potential and force."""
import argparse
import csv
import hashlib
import json
import re
import tempfile
from collections import defaultdict
from pathlib import Path

import numpy as np

BASELINE = (8, 15)
EARLIER_START = (7, 15)
CANDIDATES = (BASELINE, EARLIER_START, (8, 19), (9, 19), (7, 19))
BAND_EDGES = np.arange(2, 33, 6)
RADII = np.arange(1, 33)


def csv_rows(path):
    with path.open(newline="") as stream:
        yield from csv.DictReader(stream)


def write_csv(path, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def covariance(samples):
    delta = samples - samples.mean(axis=0)
    return (len(delta) - 1) / len(delta) * (delta.T @ delta)


def variance(samples):
    return np.diag(covariance(samples))


def read_input(folder):
    manifest = json.loads((folder / "SUMMARY.json").read_text())
    configs = manifest["cohorts"]
    if (manifest["radii"] != list(RADII) or manifest["tau_ref"] != 2
            or configs["full71"] != list(range(100, 801, 10))
            or configs["common70"] != configs["full71"][:-1]):
        raise ValueError("Unexpected reference time, radii or configuration ordering")
    designs = [("full71", 1)] + [("common70", b) for b in manifest["block_sizes"]]
    align = {}
    for cohort, size in designs:
        ids = configs[cohort]
        if len(ids) % size:
            raise ValueError("Unexpected unequal jackknife blocks")
        align[cohort, size] = tuple((ids[i], ids[i + size - 1]) for i in range(0, len(ids), size))

    def fit_key(row):
        return row["cohort"], int(row["block_size"]), int(row["ratio_first"]), int(row["ratio_last"])

    fits = defaultdict(dict)
    for row in csv_rows(folder / "window_blocking.csv"):
        key, radius = fit_key(row), int(row["r_over_a"])
        if radius in fits[key] or int(row["n_blocks"]) != len(align[key[:2]]):
            raise ValueError("Duplicate fit or incorrect block count")
        fits[key][radius] = row

    samples = defaultdict(dict)
    for row in csv_rows(folder / "window_replicates.csv"):
        key = fit_key(row)
        index = int(row["omitted_first"]), int(row["omitted_last"]), int(row["r_over_a"])
        if index in samples[key]:
            raise ValueError("Duplicate replicate row")
        samples[key][index] = float(row["aE"])

    windows = [tuple(window) for window in manifest["windows"]]
    expected = {(cohort, size, *window) for cohort, size in designs for window in windows}
    if fits.keys() != expected or samples.keys() != expected or not set(CANDIDATES) <= set(windows):
        raise ValueError("Incomplete fit and replica tables")
    results = {}
    for key in sorted(expected):
        rows = [fits[key][r] for r in RADII]
        ordered = align[key[:2]]
        if len(rows) != len(fits[key]) or len(samples[key]) != len(ordered) * len(RADII):
            raise ValueError("Unexpected numbers of potentials or replicas")
        sample = np.array([[samples[key][a, b, r] for r in RADII] for a, b in ordered])
        central = np.array([float(row["aE"]) for row in rows])
        np.testing.assert_allclose(np.sqrt(variance(sample)), [float(row["jackknife_se"]) for row in rows],
                                   atol=1e-13, rtol=2e-9)
        results[key] = central, sample
    for key, (central, sample) in results.items():
        control, control_sample = results[(*key[:2], *BASELINE)]
        np.testing.assert_allclose(central - control,
                                   [float(fits[key][r]["aE_minus_control"]) for r in RADII],
                                   atol=1e-13, rtol=2e-9)
        np.testing.assert_allclose(np.sqrt(variance(sample - control_sample)),
                                   [float(fits[key][r]["paired_se_vs_control"]) for r in RADII],
                                   atol=1e-13, rtol=2e-9)
    return manifest, results


def radial_tables(results):
    potential, force, matrices = [], [], {}
    for (cohort, size, lo, hi), (central, sample) in results.items():
        control, control_sample = results[(cohort, size, *BASELINE)]
        prefix = f"{cohort}_b{size}_w{lo}_{hi}"
        for label, positions, values, draws, change, difference, table in (
            ("potential", RADII, central, sample, central - control, sample - control_sample, potential),
            ("force", RADII[:-1] + 0.5, np.diff(central), np.diff(sample, axis=1),
             np.diff(central - control), np.diff(sample - control_sample, axis=1), force),
        ):
            cov = covariance(draws)
            paired = covariance(difference)
            matrices[f"{prefix}_{label}_cov"] = cov
            matrices[f"{prefix}_{label}_delta_cov"] = paired
            table.extend(dict(cohort=cohort, block_size=size, n_blocks=len(draws),
                              ratio_first=lo, ratio_last=hi, r_over_a=r, value=x, jackknife_se=e,
                              value_minus_control=d, paired_se_vs_control=s)
                         for r, x, e, d, s in zip(positions, values, np.sqrt(np.diag(cov)),
                                                  change, np.sqrt(np.diag(paired))))
    return potential, force, matrices


def plot(path, results):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    central, sample = results[("full71", 1, *BASELINE)]
    fig, (pot, force, drift) = plt.subplots(3, 1, figsize=(10, 9), sharex=True, constrained_layout=True,
                                         gridspec_kw={"height_ratios": [1, 1, 0.85]})
    fig.suptitle("qX static potential and discrete force", fontsize=17, fontweight="bold")
    pot.set_title("71 configurations · reference separation 2 · baseline [8, 15] · unblocked errors",
                  fontsize=10, loc="left")
    pot.errorbar(RADII, central, yerr=np.sqrt(variance(sample)), fmt="o", color="#18516C", ms=3, capsize=2)
    pot.set_ylabel(r"$aV(r)$")
    mid = RADII[:-1] + 0.5
    force.errorbar(mid, np.diff(central), yerr=np.sqrt(variance(np.diff(sample, axis=1))),
                   fmt="o", color="#007B71", ms=3, capsize=2)
    force.set_ylabel(r"$a^2 F(r)$")
    colors = ("#A64830", "#116F83", "#6E5A8B", "#3760AC")
    for i, ((lo, hi), color) in enumerate(zip(CANDIDATES[1:], colors)):
        other, other_sample = results[("full71", 1, lo, hi)]
        drift.errorbar(mid + 0.13 * (i - 1.5), 1000 * np.diff(other - central),
                       yerr=1000 * np.sqrt(variance(np.diff(other_sample - sample, axis=1))),
                       fmt="o", color=color, ms=2.6, capsize=1.4, label=f"[{lo}, {hi}]")
    drift.axhline(0, color="0.5", lw=0.7)
    drift.set(title="Paired force shifts from changing the fit window",
              xlabel=r"$r/a$ (force at half-integer midpoints)", ylabel=r"$10^3$ × force shift")
    drift.legend(ncol=4, frameon=False, loc="upper left", fontsize=8)
    for ax in (pot, force, drift):
        ax.grid(axis="y", color="#e2e9ed")
        ax.set_axisbelow(True)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    fig.savefig(path.with_suffix(".svg"))
    fig.savefig(path.with_suffix(".png"), dpi=180)
    plt.close(fig)


def read_reference(root, repo, configs):
    from scipy.io import loadmat

    saved = repo / "laplace_static/validation/qx_static_gaussian_ensemble/published/matched_reference_ref2"
    receipt = json.loads((saved / "SUMMARY.json").read_text())
    paths = {"potential": root / "potential_qX.dat", "mat": root / "HYP2/pav_all.mat",
             "log": root / "log/qX_p2.ms10.log"}
    for key, path in paths.items():
        if sha256(path) != receipt[f"reference_{key}_sha256"]:
            raise ValueError(f"Reference checksum differs from the earlier verified archive: {path}")
    ids = [int(cfg) for cfg in re.findall(r"^\s*Configuration no (\d+) fully processed\b",
                                          paths["log"].read_text(), re.MULTILINE)]
    if ids != list(range(1, 802)):
        raise ValueError("Unexpected reference configuration order")
    table = np.loadtxt(paths["potential"], ndmin=2)
    radius_ids = table[:, 0].astype(int)
    if not np.array_equal(radius_ids, RADII[1:]):
        raise ValueError("Expected reference distances r/a=2,...,32")
    pav = loadmat(paths["mat"], variable_names=["pav"], struct_as_record=False)["pav"][0, 0]
    full = np.asarray(pav.pV0[:, :, 0, 3], dtype=float)
    if full.shape != (len(ids), len(RADII)) or not np.isfinite(full).all():
        raise ValueError("Unexpected or nonfinite reference series")
    np.testing.assert_allclose(full[:, 1:].mean(axis=0), table[:, 1], rtol=0, atol=5.00001e-7)
    subset = full[np.array(configs) - 1, 1:]
    mean = subset.mean(axis=0)
    jk = (subset.sum(axis=0) - subset) / (len(configs) - 1)

    previous = [row for row in csv_rows(saved / "comparison.csv")
                if (int(row["ratio_first"]), int(row["ratio_last"])) == BASELINE]
    if len(previous) != 11:
        raise ValueError("Expected 11 archived reference checks at the baseline window")
    errors = np.sqrt(variance(jk))
    for row in previous:
        index = int(row["r_over_a"]) - 2
        np.testing.assert_allclose([mean[index], errors[index]],
                                   [float(row["aV_ref71"]), float(row["se_ref71"])],
                                   rtol=2e-9, atol=2e-12)
    return mean, jk, {f"{key}_sha256": receipt[f"reference_{key}_sha256"] for key in paths}


def reference_tables(results, reference, windows, matrices):
    from scipy.stats import chi2

    ref, ref_jk = reference
    differences, tests = [], []
    for lo, hi in windows:
        energy, reps = results[("full71", 1, lo, hi)]
        energy, reps = energy[1:], reps[:, 1:]
        for label, rv, g, gj, ref_value, rj in (
            ("potential", RADII[1:], energy, reps, ref, ref_jk),
            ("force", RADII[1:-1] + 0.5, np.diff(energy), np.diff(reps, axis=1),
             np.diff(ref), np.diff(ref_jk, axis=1)),
        ):
            residual, paired = g - ref_value, covariance(gj - rj)
            matrices[f"w{lo}_{hi}_{label}_paired_reference_cov"] = paired
            for r, gauss, ref_est, delta, error in zip(rv, g, ref_value, residual, np.sqrt(np.diag(paired))):
                differences.append(dict(observable=label, ratio_first=lo, ratio_last=hi, r_over_a=r,
                                        gaussian=gauss, reference_71=ref_est, difference=delta, paired_se=error))
            try:
                factor = np.linalg.cholesky(paired)
            except np.linalg.LinAlgError:
                tests.append(dict(observable=label, ratio_first=lo, ratio_last=hi,
                                  status="singular_covariance", offset="", chi2="", dof="",
                                  p_gaussian_approx="", condition_inf=""))
                continue
            white_residual = np.linalg.solve(factor, residual)
            if label == "potential":
                white_one = np.linalg.solve(factor, np.ones(len(rv)))
                offset = white_one @ white_residual / (white_one @ white_one)
                white_residual -= offset * white_one
            else:
                offset = 0.
            dof = len(rv) - int(label == "potential")
            q = float(white_residual @ white_residual)
            tests.append(dict(observable=label, ratio_first=lo, ratio_last=hi, status="ok",
                              offset=offset, chi2=q, dof=dof, p_gaussian_approx=chi2.sf(q, dof),
                              condition_inf=np.linalg.cond(paired, np.inf)))
    return differences, tests


def band_force(potential):
    """Average lattice force between consecutive radial band endpoints."""
    return np.diff(potential[..., BAND_EDGES - 2], axis=-1) / np.diff(BAND_EDGES)


def blocked_reference_bands(manifest, results, reference):
    full = manifest["cohorts"]["full71"]
    ids = manifest["cohorts"]["common70"]
    mean, replicas = reference
    # The reference estimator is a mean, so invert the delete-one means.
    rows = len(full) * mean - (len(full) - 1) * replicas
    rows = rows[[full.index(cfg) for cfg in ids]]
    count = len(rows)
    total = rows.sum(axis=0)
    ref_force = band_force(total / count)
    windows = [tuple(window) for window in manifest["windows"]]
    result = []

    for size in manifest["block_sizes"]:
        block_sums = rows.reshape(count // size, size, -1).sum(axis=1)
        ref_replicas = (total - block_sums) / (count - size)
        for lo, hi in windows:
            energy, gauss_replicas = results[("common70", size, lo, hi)]
            gaussian = band_force(energy[1:])
            paired_se = np.sqrt(variance(band_force(gauss_replicas[:, 1:] - ref_replicas)))
            for i, (left, right) in enumerate(zip(BAND_EDGES[:-1], BAND_EDGES[1:])):
                result.append(dict(ratio_first=lo, ratio_last=hi, r_left_over_a=left,
                                   r_right_over_a=right, n_configurations=count,
                                   block_size=size, n_blocks=count // size, gaussian=gaussian[i],
                                   reference=ref_force[i], difference=gaussian[i] - ref_force[i],
                                   paired_se=paired_se[i]))
    return result


def plot_reference_bands(path, rows, block_sizes):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.3), sharey=True, constrained_layout=True)
    midpoints = (BAND_EDGES[:-1] + BAND_EDGES[1:]) / 2
    for ax, window in zip(axes, (BASELINE, EARLIER_START)):
        selected = [row for row in rows if (row["ratio_first"], row["ratio_last"]) == window]
        for i, (size, color) in enumerate(zip((min(block_sizes), max(block_sizes)),
                                              ("#18516C", "#A64830"))):
            subset = [row for row in selected if row["block_size"] == size]
            ax.errorbar(midpoints + (i - 0.5) * 0.55,
                        [1e3 * row["difference"] for row in subset],
                        yerr=[1e3 * row["paired_se"] for row in subset], color=color,
                        fmt="o", capsize=2.5, label=f"Block size {size}")
        ax.axhline(0, color="0.4", linewidth=0.75)
        ax.grid(axis="y", color="#e2e9ed")
        ax.set_axisbelow(True)
        ax.set_title(f"Window [{window[0]}, {window[1]}]")
        ax.set_xlabel(r"Radial band ($r/a$)")
        ax.set_xticks(midpoints)
        ax.set_xticklabels([f"{left}–{right}" for left, right in zip(BAND_EDGES[:-1], BAND_EDGES[1:])])
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    axes[0].set_ylabel(r"$10^3 a^2(F_{\mathrm{G}}-F_{\mathrm{ref}})$")
    axes[1].legend(loc="upper left", frameon=False)
    fig.suptitle("Radial-band force differences on 70 matched qX configurations")
    fig.savefig(path.with_suffix(".svg"))
    fig.savefig(path.with_suffix(".png"), dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Directory from the plateau-blocking run")
    parser.add_argument("--output", type=Path, required=True, help="New result directory")
    parser.add_argument("--repo", type=Path, default=Path.cwd())
    parser.add_argument("--reference-dir", type=Path, help="Optional verified qX reference directory")
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a new output directory")

    manifest, results = read_input(args.input)
    potential, force, matrices = radial_tables(results)
    summary = {
        "radii": RADII.tolist(), "force_midpoints": (RADII[:-1] + 0.5).tolist(),
        "reference_separation": manifest["tau_ref"], "baseline_window": BASELINE,
        "windows_analyzed": manifest["windows"],
        "sensitivity_windows": [w for w in manifest["windows"] if tuple(w) != BASELINE],
        "cohorts": manifest["cohorts"],
        "plateau_blocking": {key: manifest[key] for key in
                             ("input_sha256", "window_weights", "blocking")},
        "block_sizes": manifest["block_sizes"],
        "force": "Nearest-neighbor potential difference in lattice units at the midpoint",
        "input_sha256": {f: sha256(args.input/f) for f in
                         ("SUMMARY.json", "window_blocking.csv", "window_replicates.csv")},
        "covariance": "Aligned delete-block replicas. Full-cohort block size 1 is used for joint reference tests.",
    }
    if args.reference_dir:
        mean, replicas, reference_hashes = read_reference(
            args.reference_dir, args.repo, manifest["cohorts"]["full71"])
        summary["matched_reference"] = {
            "inputs": reference_hashes, "common_radii": RADII[1:].tolist(),
            "mapping": "Reference MAT rows follow completed measurements in the log",
            "band_cohort": "common70", "band_edges": BAND_EDGES.tolist(),
        }
        reference = mean, replicas
        comparisons, fits = reference_tables(results, reference, manifest["windows"], matrices)
        bands = blocked_reference_bands(manifest, results, reference)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".dense-radial.", dir=args.output.parent) as temp:
        result = Path(temp) / "result"
        result.mkdir()
        write_csv(result / "potential.csv", potential)
        write_csv(result / "force.csv", force)
        if args.reference_dir:
            write_csv(result / "reference_comparison.csv", comparisons)
            write_csv(result / "reference_shape_tests.csv", fits)
            write_csv(result / "reference_band_comparison.csv", bands)
            plot_reference_bands(result / "reference_band_comparison", bands, manifest["block_sizes"])
        np.savez_compressed(result / "radial_covariance.npz", **matrices)
        (result / "SUMMARY.json").write_text(json.dumps(summary, indent=2) + "\n")
        plot(result / "potential_and_force", results)
        result.rename(args.output)
    print(f"Wrote radial potential, force and covariance outputs to {args.output}")


if __name__ == "__main__":
    main()
