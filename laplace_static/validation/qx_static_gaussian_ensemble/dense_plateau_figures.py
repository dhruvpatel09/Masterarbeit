#!/usr/bin/env python3
"""Plot dense qX effective-energy plateaus, endpoint sweeps and GEVP diagnostics."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import tempfile

import matplotlib
matplotlib.use("Agg")

from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

from scan_plateau_windows import read_tables


RADII = tuple(range(1, 33))
STARTS = tuple(range(3, 32))
BASELINE = (8, 15)
REFERENCE = 2
EXAMPLE_RADII = (4, 12, 22, 30)
BLUE = "#14566E"
RED = "#9E4635"
TEAL = "#00786D"
PURPLE = "#6E5285"
REFERENCES = (0, 2, 4, 6)
COLORS = {0: PURPLE, 2: BLUE, 4: TEAL, 6: RED, None: "#4F5965"}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_scan(path, inputs):
    receipt_path = path.with_suffix(".json")
    receipt = json.loads(receipt_path.read_text())
    hashes = {name: sha256(inputs / name)
              for name in ("effective_energies.csv", "jackknife_replicates.csv")}
    if (hashes != receipt["input_sha256"] or receipt["tau_ref"] != REFERENCE
            or tuple(receipt["baseline_window"]) != BASELINE
            or tuple(receipt["radii"]) != RADII):
        raise ValueError("Window scan and effective-energy provenance differ")

    rows = {}
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            key = tuple(int(row[field]) for field in ("r_over_a", "ratio_first", "ratio_last"))
            if key in rows:
                raise ValueError(f"Duplicate scan row {key}")
            rows[key] = row
    expected = {(r, lo, hi) for r in RADII for lo in STARTS for hi in STARTS if hi - lo >= 3}
    if rows.keys() != expected or len(rows) != receipt["attempted_fits"]:
        raise ValueError("Window scan does not cover the full endpoint grid")
    return rows, {"energy_input_sha256": hashes, "window_scan_sha256": sha256(path),
                  "window_scan_summary_sha256": sha256(receipt_path)}


def configure(ax):
    ax.grid(axis="y", color="#e4eaee", linewidth=0.7)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def plateau_figure(path, central, scan):
    with PdfPages(path) as pdf:
        for last in (20, 31):
            for i in range(0, len(RADII), 8):
                radii = RADII[i:i + 8]
                fig, axes = plt.subplots(4, 2, figsize=(10, 9), sharex=True,
                                         constrained_layout=True)
                for ax, radius in zip(axes.flat, radii):
                    fit = scan[(radius, *BASELINE)]
                    if fit["status"] != "ok":
                        raise ValueError(f"Missing baseline plateau at r/a={radius}")
                    level, fit_se = (float(fit[name]) for name in ("aE", "jackknife_se"))
                    points = [(tau, central[radius, "full_gevp", REFERENCE, tau])
                              for tau in range(STARTS[0], last + 1)]
                    points = [(tau, row) for tau, row in points if row["status"] == "ok"]
                    t, ratios = zip(*points)
                    ax.axvspan(BASELINE[0] - 0.5, BASELINE[1] + 0.5, color="#edf4f6", linewidth=0)
                    ax.fill_between(BASELINE, level - fit_se, level + fit_se,
                                    color=TEAL, alpha=0.24, linewidth=0)
                    ax.hlines(level, *BASELINE, color=TEAL, linewidth=1.4)
                    ax.errorbar(t, [float(row["aE_eff"]) for row in ratios],
                                yerr=[float(row["jackknife_se"]) for row in ratios],
                                fmt="o", ms=2.8, capsize=1.8, linewidth=0.85, color=BLUE)
                    ax.set_title(f"r/a = {radius}", loc="left", fontsize=10)
                    ax.set_xlim(2.5, last + 0.5)
                    configure(ax)
                for ax in axes[-1]:
                    ax.set_xlabel(r"Ratio start $\tau/a$")
                for ax in axes[:, 0]:
                    ax.set_ylabel(r"$aE_{\mathrm{eff}}$")
                fig.suptitle(f"Ground-state effective energies, r/a = {radii[0]}–{radii[-1]}\n"
                             f"Reference separation 2 · ratios 3–{last} · [8,15] fit and jackknife band")
                pdf.savefig(fig)
                plt.close(fig)


def endpoint_figure(path, scan):
    fig, axes = plt.subplots(len(EXAMPLE_RADII), 2, figsize=(10, 9),
                             sharex="col", sharey="row", constrained_layout=True)
    early = [(lo, BASELINE[1]) for lo in range(3, 13)]
    late = [(BASELINE[0], hi) for hi in range(11, 32)]
    for radius, panels in zip(EXAMPLE_RADII, axes):
        for endpoint, (ax, windows) in enumerate(zip(panels, (early, late))):
            points = [(window[endpoint], scan[radius, *window]) for window in windows]
            valid = [(t, row) for t, row in points if row.get("paired_se_vs_8_15")]
            t, rows = zip(*valid)
            ax.axhline(0, color="0.42", linewidth=0.7)
            ax.axvline(BASELINE[endpoint], color="#a6b2bc", linewidth=0.9, linestyle="--")
            ax.errorbar(t, [1e3 * float(row["aE_minus_8_15"]) for row in rows],
                        yerr=[1e3 * float(row["paired_se_vs_8_15"]) for row in rows],
                        color=(BLUE, RED)[endpoint], fmt="o-", linewidth=0.8, ms=3, capsize=2)
            ax.set_title(f"r/a = {radius}", loc="left", fontsize=10)
            configure(ax)
        panels[0].set_ylabel(r"$10^3\,a\Delta E$")
    axes[-1, 0].set(xticks=tuple(range(3, 13)), xlabel="First ratio start (last fixed at 15)")
    axes[-1, 1].set(xticks=(11, 15, 18, 20, 24, 28, 30, 31),
                    xlabel="Last ratio start (first fixed at 8)")
    fig.suptitle("Plateau sensitivity to the fit endpoints\n"
                 "Energy differences from [8,15] with paired jackknife standard errors")
    fig.savefig(path)
    plt.close(fig)


def ratio_contrasts(central, replicas):
    for radius in RADII:
        for ref in (0, 4, 6, None):
            method = "flat" if ref is None else "full_gevp"
            for tau in STARTS:
                tested = (radius, method, ref, tau)
                control = (radius, "full_gevp", REFERENCE, tau)
                tested_status, control_status = (central[key]["status"] for key in (tested, control))
                row = dict(r_over_a=radius, method=method, tau_ref=ref, ratio_first=tau,
                           control_tau_ref=REFERENCE, tested_status=tested_status,
                           control_status=control_status, aE_eff_difference=None, paired_se=None)
                if tested_status == control_status == "ok":
                    row["aE_eff_difference"] = (float(central[tested]["aE_eff"])
                                                - float(central[control]["aE_eff"]))
                    diff = replicas[tested] - replicas[control]
                    row["paired_se"] = np.sqrt((len(diff) - 1) * np.mean((diff - diff.mean())**2))
                yield row


def gevp_figure(path, central, contrasts):
    method_label = {ref: f"Reference {ref}" for ref in REFERENCES}
    method_label[None] = "Flat projection"
    with PdfPages(path) as pdf:
        for compared, title in (((0, 4, 6), "GEVP reference-separation sensitivity"),
                                ((None,), "Flat projection and ground-state GEVP")):
            fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, constrained_layout=True)
            for ax, radius in zip(axes.flat, EXAMPLE_RADII):
                ax.axvspan(7.5, 15.5, color="#edf4f6", linewidth=0)
                ax.axhline(0, color="0.42", linewidth=0.7)
                for i, ref in enumerate(compared):
                    rows = [row for row in contrasts if row["r_over_a"] == radius
                            and row["tau_ref"] == ref and row["paired_se"] is not None]
                    tau = np.array([row["ratio_first"] for row in rows])
                    ax.errorbar(tau + (i - (len(compared) - 1) / 2) * 0.17,
                                [1e3 * row["aE_eff_difference"] for row in rows],
                                yerr=[1e3 * row["paired_se"] for row in rows], fmt="o",
                                color=COLORS[ref], capsize=1.7, ms=2.5, linewidth=0.8,
                                label=method_label[ref])
                ax.set_title(f"r/a = {radius}", loc="left", fontsize=10)
                ax.set(xlim=(2.5, 31.5), xticks=(3, 8, 15, 20, 24, 28, 31))
                configure(ax)
            for ax in axes[-1]:
                ax.set_xlabel(r"Ratio start $\tau/a$")
            for ax in axes[:, 0]:
                ax.set_ylabel(r"$10^3\,a\Delta E_{\mathrm{eff}}$")
            axes[0, 0].legend(frameon=False, fontsize=8)
            fig.suptitle(title + "\nDifferences from reference separation 2 with paired jackknife standard errors")
            pdf.savefig(fig)
            plt.close(fig)

        fig, (gap, condition) = plt.subplots(2, 1, figsize=(9, 7), constrained_layout=True)
        gap.axvspan(7.5, 15.5, color="#edf4f6", linewidth=0)
        for radius, color in zip(EXAMPLE_RADII, (BLUE, TEAL, PURPLE, RED)):
            rows = [central[radius, "full_gevp", REFERENCE, tau] for tau in STARTS]
            values = [float(row["leading_relative_gap"]) if row["leading_relative_gap"] else np.nan
                      for row in rows]
            gap.plot(STARTS, values, "o-", ms=2.6, color=color, label=f"r/a = {radius}")
        gap.set(xlabel=r"Ratio start $\tau/a$", ylabel="Leading relative eigenvalue gap",
                title="Reference separation 2")
        gap.legend(ncol=4, frameon=False, fontsize=9)
        for ref in REFERENCES:
            condition.plot(RADII, [float(central[r, "full_gevp", ref, ref]["metric_condition"])
                                   for r in RADII], "o-", ms=2.6, color=COLORS[ref],
                           label=method_label[ref])
        condition.set(xlabel="r/a", ylabel="Reference metric condition number", yscale="log")
        condition.legend(ncol=4, frameon=False, fontsize=9)
        configure(gap)
        configure(condition)
        fig.suptitle("GEVP eigenvalue separation and reference metric conditioning")
        pdf.savefig(fig)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Dense effective-energy CSV directory")
    parser.add_argument("--scan", type=Path, required=True, help="Window scan CSV with its adjacent JSON receipt")
    parser.add_argument("--output", type=Path, required=True, help="New directory for PDFs and numerical diagnostics")
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a new output directory")
    scan, provenance = read_scan(args.scan, args.input)
    central, replicas = read_tables(args.input, RADII)
    contrasts = list(ratio_contrasts(central, replicas))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".plateau-figures.", dir=args.output.parent) as temp:
        output = Path(temp) / "result"
        output.mkdir()
        with (output / "gevp_ratio_contrasts.csv").open("x", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(contrasts[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(contrasts)
        plateau_figure(output / "effective_energy_plateaus.pdf", central, scan)
        endpoint_figure(output / "plateau_endpoint_sweeps.pdf", scan)
        gevp_figure(output / "gevp_diagnostics.pdf", central, contrasts)
        provenance.update(radii=RADII, example_radii=EXAMPLE_RADII, baseline_window=BASELINE,
                          tau_ref=REFERENCE, compared_reference_separations=[0, 4, 6],
                          includes_flat_projection=True, ratio_first_range=[STARTS[0], STARTS[-1]])
        (output / "SUMMARY.json").write_text(json.dumps(provenance, indent=2) + "\n")
        output.rename(args.output)
    print(f"Wrote plateau and GEVP figures to {args.output}")


if __name__ == "__main__":
    main()
