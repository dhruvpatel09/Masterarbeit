#!/usr/bin/env python3
"""Compare the qX Gaussian and reference potentials on their common cohort."""
import argparse
import csv
import hashlib
import json
import re
import tempfile
from collections import namedtuple
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.io import loadmat
from scipy.stats import chi2

from radial_covariance import (PUBLISHED, WINDOWS, analyze, jackknife_cov,
                               load_energies, whiten, write_csv)


Comparison = namedtuple(
    "Comparison", "ratio_first ratio_last r_over_a aE_gevp se_gevp aV_ref71 "
    "se_ref71 aV_ref801 se_ref801 gevp_minus_ref71 se_paired se_zero_cross_covariance")
ShapeFit = namedtuple(
    "ShapeFit", "ratio_first ratio_last covariance free_offset omitted_radius "
    "offset offset_se chi2 dof p_gaussian_approx")


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gaussian_windows(jackknife):
    radial = PUBLISHED / "radial_plateau_ref2"
    receipt = json.loads((radial / "SUMMARY.json").read_text())
    baseline = PUBLISHED / "effective_energy_full71/effective_energies.csv"
    for path, key in ((baseline, "baseline_sha256"), (jackknife, "jackknife_sha256")):
        if sha256(path) != receipt[key]:
            raise ValueError("{} differs from the published Gaussian input".format(path))
    configs = receipt["configurations"]
    if sorted(configs) != list(range(100, 801, 10)):
        raise ValueError("Expected configurations 100 through 800 at stride 10")
    radii = receipt["radii"]
    times = list(range(min(a for a, _ in WINDOWS), max(b for _, b in WINDOWS) + 1))
    values, replicas = load_energies(baseline, jackknife, radii, configs,
                                     times, receipt["reference_separation"])
    control = PUBLISHED / "fixed_projection_ref2_train8/window_comparison.csv"
    fits = analyze(values, replicas, radii, times, control)

    with (radial / "radial_jackknife.csv").open(newline="") as stream:
        saved = {int(row["omitted_configuration"]): row for row in csv.DictReader(stream)}
    saved_replicas = [[float(saved[cfg]["r{}".format(r)]) for r in radii] for cfg in configs]
    np.testing.assert_allclose(fits[WINDOWS[0]][1], saved_replicas, rtol=2e-8, atol=2e-11)
    return receipt, fits


def matched_reference(root, configs, gaussian_radii):
    table_path = root / "potential_qX.dat"
    mat_path = root / "HYP2/pav_all.mat"
    log_path = root / "log/qX_p2.ms10.log"
    expected = json.loads((PUBLISHED / "review_inputs/reference_tests.json").read_text())
    table_hash = sha256(table_path)
    if table_hash != expected["reference_sha256"]:
        raise ValueError("Reference potential differs from the published overlay input")

    log = log_path.read_text()
    ids = [int(cfg) for cfg in re.findall(
        r"^\s*Configuration no (\d+) fully processed\b", log, re.MULTILINE)]
    if ids != list(range(1, 802)):
        raise ValueError("Expected 801 completed reference configurations in order")
    row_for_config = {cfg: row for row, cfg in enumerate(ids)}
    table = np.loadtxt(str(table_path))
    table_radii = table[:, 0].astype(int)
    radii = [int(r) for r in table_radii if int(r) in gaussian_radii]
    if len(radii) != 11 or 28 not in radii:
        raise ValueError("Expected 11 common radii including 28")

    pav = loadmat(str(mat_path), variable_names=["pav"],
                  struct_as_record=False)["pav"][0, 0]
    series = np.asarray(pav.pV0[:, :, 0, 3], dtype=float)
    if series.shape != (len(ids), 32) or not np.isfinite(series).all():
        raise ValueError("Unexpected or nonfinite reference series")
    np.testing.assert_allclose(series[:, table_radii - 1].mean(axis=0), table[:, 1],
                               rtol=0, atol=5.00001e-7)

    cols = np.asarray(radii) - 1
    full = series[:, cols]
    bins = np.flatnonzero(np.asarray(pav.Bsizes).ravel() == 1)
    if bins.size != 1:
        raise ValueError("Expected one bin-size-one entry")
    archived = np.stack([np.asarray(pav.jkV0[int(bins[0]), col, 0, 3]).squeeze()
                         for col in cols], axis=1)
    if archived.shape != full.shape or not np.isfinite(archived).all():
        raise ValueError("Expected 801 finite archive replicas at each common radius")
    full_mean = full.mean(axis=0)
    reconstructed = full_mean + (full_mean - full) / (len(ids) - 1)
    comparison = float(np.max(np.abs(archived - reconstructed)))

    # The MAT rows are assigned IDs in the order of the completed measurements.
    subset = full[[row_for_config[cfg] for cfg in configs]]
    mean = subset.mean(axis=0)
    replicas = mean + (mean - subset) / (len(configs) - 1)
    published = np.asarray([table[table_radii == r, 1:][0] for r in radii])
    provenance = {
        "reference_potential_sha256": table_hash,
        "reference_mat_sha256": sha256(mat_path),
        "reference_log_sha256": sha256(log_path),
        "reference_configuration_count": len(ids),
        "reference_mat_slice_matlab": "pav.pV0(:,:,1,4)",
        "reference_row_mapping": "Assume MAT rows follow completed measurement log order.",
        "archive_replica_max_abs_difference": comparison,
    }
    return radii, mean, replicas, published, provenance


def shape_fit(values, covariance, free_offset):
    solve = whiten(covariance)
    offset, error = 0.0, ""
    if free_offset:
        one = np.ones(len(values))
        weighted_one = solve(one)
        information = one @ weighted_one
        offset = float(values @ weighted_one / information)
        error = float(information ** -0.5)
    centered = values - offset
    statistic = float(centered @ solve(centered))
    dof = len(values) - int(free_offset)
    return offset, error, statistic, dof, float(chi2.sf(statistic, dof))


def compare_windows(fits, gaussian_radii, radii, ref, ref_jk, published):
    indices = [gaussian_radii.index(r) for r in radii]
    reference_cov = jackknife_cov(ref_jk)
    reference_se = np.sqrt(np.diag(reference_cov))
    comparisons, tests, covariances = [], [], []
    for (first, last), (energy, replicas, gaussian_cov, _) in fits.items():
        window_energy = energy[indices]
        covariance = gaussian_cov[np.ix_(indices, indices)]
        unpaired = covariance + reference_cov
        residual = window_energy - ref
        paired = jackknife_cov(replicas[:, indices] - ref_jk)
        for i, radius in enumerate(radii):
            comparisons.append(Comparison(first, last, radius, window_energy[i],
                                          np.sqrt(covariance[i, i]), ref[i], reference_se[i],
                                          *published[i], residual[i], np.sqrt(paired[i, i]),
                                          np.sqrt(unpaired[i, i])))
            covariances.extend((first, last, radius, other, cov)
                               for other, cov in zip(radii, paired[i]))
        for label, matrix in (("paired", paired), ("zero_cross_covariance", unpaired)):
            for free in (False, True):
                fit = shape_fit(residual, matrix, free)
                tests.append(ShapeFit(first, last, label, free, "", *fit))
        for i, radius in enumerate(radii):
            keep = np.arange(len(radii)) != i
            fit = shape_fit(residual[keep], paired[np.ix_(keep, keep)], True)
            tests.append(ShapeFit(first, last, "paired", True, radius, *fit))
    return comparisons, tests, covariances


def save_plot(figure, out, name):
    figure.savefig(str(out / (name + ".png")), dpi=160)
    svg = out / (name + ".svg")
    figure.savefig(str(svg))
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    plt.close(figure)


def make_plots(out, comparisons, tests):
    first, last = WINDOWS[0]
    primary = [row for row in comparisons if (row.ratio_first, row.ratio_last) == (first, last)]
    radii = [row.r_over_a for row in primary]
    r28 = [row for row in comparisons if row.r_over_a == 28]
    paired_full = [row for row in tests if row[2:5] == ("paired", True, "")]
    paired_holdout = [row for row in tests if row[2:5] == ("paired", True, 28)]
    colors = {"gaussian": "#205b75", "matched": "#a75831"}

    fig, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=(7, 6), constrained_layout=True)
    marker_offset = 0.30
    top.errorbar([r - marker_offset for r in radii], [row.aE_gevp for row in primary],
                 yerr=[row.se_gevp for row in primary], fmt="o", ms=4, capsize=1.5,
                 color="#0072B2", label="Gaussian GEVP, 71")
    top.errorbar(radii, [row.aV_ref71 for row in primary], yerr=[row.se_ref71 for row in primary],
                 fmt="s", ms=4, capsize=1.5, color="#D55E00", mfc="none",
                 label="Matched reference, 71")
    top.errorbar([r + marker_offset for r in radii], [row.aV_ref801 for row in primary],
                 yerr=[row.se_ref801 for row in primary], fmt="x", ms=4, capsize=1.5,
                 color="#00865F", label="Published reference, 801")
    top.set(ylabel=r"$aE$ or $aV$", title="qX matched reference comparison [{}–{}]".format(first, last))
    top.legend(frameon=False)
    top.text(0.98, 0.04, "Markers shifted horizontally for visibility",
             transform=top.transAxes, ha="right", fontsize=8, color="0.35")
    bottom.axhline(0, color="0.65", lw=0.8)
    bottom.axhline(paired_full[0].offset, color=colors["matched"], ls="--", lw=1,
                   label="Fitted constant offset")
    bottom.errorbar(radii, [row.gevp_minus_ref71 for row in primary],
                    yerr=[row.se_paired for row in primary], fmt="o", ms=4, capsize=2,
                    color=colors["gaussian"], label="Difference with paired error")
    bottom.set(xlabel=r"$r/a$", ylabel=r"$aE_{\rm GEVP}-aV_{\rm ref,71}$")
    bottom.legend(frameon=False, loc="lower left", bbox_to_anchor=(0, 1), ncol=2)
    save_plot(fig, out, "matched_reference_overlay")

    x = np.arange(len(WINDOWS))
    fig, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=(7, 5.5), constrained_layout=True)
    top.axhline(0, color="0.65", lw=0.8)
    top.errorbar(x, [row.gevp_minus_ref71 for row in r28], yerr=[row.se_paired for row in r28],
                 fmt="o", capsize=3, color=colors["gaussian"])
    top.set(ylabel=r"$aE_{\rm GEVP}-aV_{\rm ref,71}$", title=r"Plateau-window sensitivity at $r/a=28$")
    for rows, color, marker, label in (
            (paired_full, colors["gaussian"], "o", "All 11 radii"),
            (paired_holdout, colors["matched"], "s", r"Holding out $r/a=28$")):
        bottom.plot(x, [row.chi2 / row.dof for row in rows], marker=marker, color=color, label=label)
    bottom.axhline(1, color="0.65", lw=0.8, ls=":")
    bottom.set(xlabel=r"Plateau window $\tau/a$", ylabel=r"Free-offset $\chi^2/{\rm dof}$")
    bottom.set_xticks(x)
    bottom.set_xticklabels(["[{},{}]".format(*window) for window in WINDOWS])
    bottom.legend(frameon=False, loc="lower left", bbox_to_anchor=(0, 1), ncol=2)
    save_plot(fig, out, "matched_reference_window_sensitivity")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jackknife", required=True, type=Path)
    parser.add_argument("--reference-dir", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path, help="New results directory")
    args = parser.parse_args()
    if args.output.exists() or args.output.is_symlink():
        parser.error("output directory already exists")

    receipt, fits = gaussian_windows(args.jackknife)
    radii, ref, ref_jk, published, provenance = matched_reference(
        args.reference_dir, receipt["configurations"], receipt["radii"])
    comparisons, tests, covariances = compare_windows(
        fits, receipt["radii"], radii, ref, ref_jk, published)
    summary = {
        "configurations": receipt["configurations"],
        "common_radii": radii,
        "windows": WINDOWS,
        "reference_separation": receipt["reference_separation"],
        "baseline_sha256": receipt["baseline_sha256"],
        "jackknife_sha256": receipt["jackknife_sha256"],
        "errors": "Paired delete-one configuration replicas. No temporal blocking.",
        **provenance,
    }

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=str(args.output.parent)) as temp:
        stage = Path(temp) / "results"
        stage.mkdir()
        write_csv(stage / "comparison.csv", Comparison._fields, comparisons)
        write_csv(stage / "shape_fits.csv", ShapeFit._fields, tests)
        write_csv(stage / "paired_covariance.csv",
                  ("ratio_first", "ratio_last", "r_over_a", "r_prime_over_a", "covariance"),
                  covariances)
        (stage / "SUMMARY.json").write_text(json.dumps(summary, indent=2) + "\n")
        make_plots(stage, comparisons, tests)
        stage.rename(args.output)

    for row in tests:
        first, last, label, free, omitted, _, _, statistic, dof, p = row
        if label == "paired" and free and omitted in ("", 28):
            print("[{},{}] omit={} chi2/dof={:.6f}/{}  approximate p={:.6g}".format(
                first, last, omitted or "none", statistic, dof, p))
    print("Wrote {}".format(args.output))


if __name__ == "__main__":
    main()
