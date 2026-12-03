#!/usr/bin/env python3
"""Render the full-cohort Gaussian review figures from the published tables."""
import argparse
import csv
import hashlib
import json
from io import StringIO
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np

from plot_projection_comparison import page as projection_page


PUBLISHED = Path(__file__).resolve().parent / "published"
FOCUS_RADII = (23, 24, 25)
WINDOWS = ((8, 15), (9, 16), (10, 17), (8, 31))
REFERENCES = (0, 2, 4, 6)
NAVY, TEAL, GRAY, ORANGE = "#192f49", "#007985", "#586c82", "#b56122"
REF_COLORS = ("#73829b", TEAL, ORANGE, "#87619b")
PANEL_SHADE = "#edf4f7"


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def read_json(path):
    return json.loads(path.read_text())


def plot_style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10, "text.color": NAVY,
        "axes.labelcolor": NAVY, "axes.titlecolor": NAVY, "axes.edgecolor": "#bac7d3",
        "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True,
        "axes.grid": True, "grid.color": "#e6edf2", "grid.linewidth": .6,
        "xtick.color": GRAY, "ytick.color": GRAY, "svg.hashsalt": "qx_full71",
    })


def page(title, subtitle):
    fig = plt.figure(figsize=(11.7, 8.3), facecolor="white")
    fig.text(.075, .937, title, fontsize=22, weight="bold")
    fig.text(.075, .891, subtitle, fontsize=10.5, color=GRAY)
    return fig


def footer(fig, *lines):
    fig.add_artist(Line2D([.075, .95], [.12, .12], color="#bdcad5", lw=.7,
                          transform=fig.transFigure))
    for i, line in enumerate(lines):
        fig.text(.075, .09 - i*.029, line, color=GRAY, fontsize=9)


def fit_key(row):
    return tuple(int(row[key]) for key in ("r_over_a", "ratio_first", "ratio_last"))


def plot_points(ax, table, color):
    ax.errorbar([int(row["ratio_first"]) for row in table], [float(row["aE_eff"]) for row in table],
                yerr=[float(row["jackknife_se"]) for row in table], color=color,
                fmt="o", ms=3.2, capsize=1.6, elinewidth=.8)


def plateau(ax, row):
    estimate, error = float(row["aE"]), float(row["jackknife_se"])
    ax.axvspan(7.5, 15.5, color=PANEL_SHADE, zorder=0)
    ax.fill_between([7.65, 15.35], estimate-error, estimate+error, color=TEAL, alpha=.22, lw=0)
    ax.hlines(estimate, 7.65, 15.35, color=TEAL, lw=1)


def energy_atlas(radii, energies, fits, early):
    title = "qX effective-energy plateaux by radius" if early else "qX effective energies through the last measured ratio"
    fig = page(title, r"71 configurations  |  Source 90  |  Full Gaussian basis  |  $N_v=100$  |  $\tau_{\mathrm{ref}}/a=2$")
    axes = fig.subplots(3, 4)
    fig.subplots_adjust(left=.09, right=.95, top=.804, bottom=.184, wspace=.31, hspace=.53)
    first, last = (4, 19) if early else (3, 31)
    fig.text(.075, .847, "Early-window view" if early else "Full time range", weight="bold", color=TEAL)
    fig.text(.95, .847, "Vertical scales vary by radius", ha="right", fontsize=9, color=GRAY)
    for ax, radius in zip(axes.flat, radii):
        selected = [row for row in energies[radius] if first <= int(row["ratio_first"]) <= last]
        plateau(ax, fits[radius, 8, 15])
        plot_points(ax, selected, NAVY)
        ax.set_title(rf"$r/a={radius}$", fontsize=12, pad=5)
        ax.set(xlim=(first-.5, last+.5), xticks=(4, 8, 12, 16, 19) if early else (3, 8, 15, 22, 31))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
        ax.tick_params(labelsize=8.5, length=2.5)
    fig.text(.024, .49, r"$aE_{\mathrm{eff}}$", va="center", rotation=90, fontsize=12)
    fig.text(.52, .131, r"Adjacent-ratio start $\tau/a$", ha="center", fontsize=11)
    footer(fig, "Point errors use 71 leave-one-configuration-out replicas.",
           "The shaded region marks [8,15]. The teal line and band show its correlated constant fit and error.")
    return fig


def gaussian_vs_flat(energies, flat, fits):
    fig = page("qX effective energies at three neighboring radii",
               "71 configurations  |  Source 90  |  100 Laplacian modes  |  Full four-profile basis")
    axes = fig.subplots(2, 3)
    fig.subplots_adjust(left=.076, right=.95, top=.8, bottom=.216, wspace=.26, hspace=.57)
    fig.text(.075, .845, r"Time-dependent Gaussian GEVP, $\tau_{\mathrm{ref}}/a=2$", color=TEAL, weight="bold")
    tone = "#6d537b"
    fig.text(.075, .511, "Flat control, symmetric log scale outside ±0.5", color=tone, weight="bold")
    for j, r in enumerate(FOCUS_RADII):
        ax = axes[0,j]
        ax.set_title(rf"$r/a={r}$", fontsize=12, pad=7)
        plateau(ax, fits[r, 8, 15])
        plot_points(ax, [row for row in energies[r] if int(row["ratio_first"]) >= 4], TEAL)
        ax.set(ylim=(-.31, .53), yticks=(-.2, 0, .2, .4))
        ax = axes[1,j]
        table = [row for row in flat[r] if int(row["ratio_first"]) >= 4]
        valid = [row for row in table if row["status"] == "ok"]
        missing = [int(row["ratio_first"]) for row in table if row["status"] != "ok"]
        ax.axvspan(7.5, 15.5, color=PANEL_SHADE, zorder=0)
        plot_points(ax, valid, tone)
        ax.plot(missing, np.full(len(missing), .055), "x", transform=ax.get_xaxis_transform(), c=GRAY, ms=4)
        ax.set_yscale("symlog", linthresh=.5)
        ax.set(ylim=(-4.5, 6), yticks=(-3,-1,0,.5,1,3), yticklabels=("−3","−1","0","0.5","1","3"))
        count = sum(int(row["ratio_first"]) >= 8 for row in valid)
        ax.text(.99, 1.06, f"[8,31]  {count}/24 usable", transform=ax.transAxes,
                ha="right", color=GRAY, fontsize=9)
    for ax in axes.flat:
        ax.set(xlim=(3.5, 31.7), xticks=(4,8,12,16,20,24,28,31))
    for ax in axes[:,0]:
        ax.set_ylabel(r"$aE_{\mathrm{eff}}$")
    fig.text(.52, .157, r"Adjacent-ratio start $\tau/a$", ha="center", fontsize=11)
    footer(fig, "The teal fit and band use [8,15]. Crosses mark starts without a usable ratio in all replicas.",
           "Point errors use 71 leave-one-configuration-out replicas.")
    return fig


def model_shape_table(fig, tests):
    ax = fig.add_axes([.519, .46, .426, .215])
    ax.axis("off")
    data = []
    for key, settings in tests.items():
        fixed = settings["conditional_exact_reference"]["p_free_offset"]
        diagonal = settings["independent_diagonal_reference_sensitivity"]["p_free_offset"]
        data.append([f"[{key.replace('-', ',')}]", f"{fixed:.2g}", f"{diagonal:.3f}"])
    table = ax.table(cellText=data, colLabels=("Ratio starts", "Fixed reference", "Diagonal reference\nerror sensitivity"),
                     colWidths=(.25,.31,.44), cellLoc="center", bbox=[0,0,1,1])
    table.auto_set_font_size(False)
    table.set_fontsize(9)
    for (i, _), cell in table.get_celld().items():
        cell.set_edgecolor("#d8e3ec")
        cell.set_facecolor("#e8f1f5" if i <= 1 else "white")
        cell.set_text_props(color=NAVY, weight="bold" if i == 0 else "normal")


def radial_correlation(radii, energy, cov, report):
    error = np.sqrt(np.diag(cov))
    fig = page("Radial correlations and the shape test",
               f"Matched omitted configurations at every radius  |  A free offset is fitted on {len(report['radii'])} matched radii")
    ax = fig.add_axes([.095,.265,.377,.535])
    ax.grid(False)
    im = ax.imshow(cov/np.outer(error,error), cmap="RdBu_r", vmin=-1, vmax=1, interpolation="nearest")
    ax.set(xticks=range(len(radii)), yticks=range(len(radii)), xticklabels=radii, yticklabels=radii,
           xlabel=r"$r/a$", ylabel=r"$r'/a$")
    ax.tick_params(length=0, labelsize=8.5)
    ax.set_title("Gaussian jackknife correlation", loc="left", weight="bold", pad=11)
    fig.colorbar(im, cax=fig.add_axes([.158,.19,.253,.014]), orientation="horizontal", ticks=[-1,-.5,0,.5,1])
    fig.text(.524, .755, "Free-offset fit", fontsize=13, weight="bold")
    fig.text(.524, .719, "Approximate p-values with 10 degrees of freedom", fontsize=9.5, color=GRAY)
    model_shape_table(fig, report["tests_by_ratio_start_window"])
    i, j = radii.index(23), radii.index(25)
    difference = energy[j] - energy[i]
    paired = np.sqrt(cov[i,i]+cov[j,j]-2*cov[i,j])
    independent = np.hypot(error[i],error[j])
    fig.text(.524,.398,rf"$aE(25)-aE(23)={difference:.5f}\pm{paired:.5f}$",fontsize=12,weight="bold")
    fig.text(.524,.355,f"The error would be {independent:.5f} with independent radii.",fontsize=9.5,color=GRAY)
    footer(fig, "The fixed-reference test conditions on the tabulated reference central values.",
           "The diagonal sensitivity adds pointwise reference variances and assumes zero reference and cross-correlations.")
    return fig


def reference_overlay(radii, energy, cov, ref, report):
    fig = page("qX plateau energies across radii",
               r"71 configurations  |  Full Gaussian GEVP  |  $N_v=100$  |  $\tau_{\mathrm{ref}}/a=2$  |  Ratio starts [8,15]")
    matched = report["radii"]
    idx = [radii.index(r) for r in matched]
    reference = np.array([ref[r] for r in matched])
    error = np.sqrt(np.diag(cov))
    ax = fig.add_axes([.09,.295,.395,.49])
    ax.set_title("Plateau estimates", loc="left", weight="bold", pad=11)
    ax.errorbar(radii,energy,yerr=error,color=TEAL,fmt="o",ms=4,capsize=2,label="Gaussian GEVP")
    ax.errorbar(matched,reference[:,0],yerr=reference[:,1],color=ORANGE,fmt="s",ms=3.5,capsize=2,label="qX reference")
    ax.set(xlabel=r"$r/a$",ylabel=r"$aE$ or $aV_{\mathrm{ref}}$",xlim=(0,33.5))
    ax.legend(loc="lower right",frameon=False,fontsize=9)
    ax = fig.add_axes([.558,.295,.389,.49])
    ax.set_title("Difference from qX reference", loc="left", weight="bold", pad=11)
    fit = report["tests_by_ratio_start_window"]["8-15"]["conditional_exact_reference"]
    ax.axhline(0,color=GRAY,lw=.8)
    ax.axhline(fit["offset"]*1e3,color=ORANGE,ls="--",lw=1,label="Fitted constant offset")
    ax.errorbar(matched,(energy[idx]-reference[:,0])*1e3,yerr=error[idx]*1e3,color=TEAL,fmt="o",ms=4,capsize=2)
    ax.set(xlabel=r"$r/a$",ylabel=r"$10^3(aE-aV_{\mathrm{ref}})$",xlim=(0,33.5))
    ax.legend(loc="upper left",frameon=False,fontsize=9)
    footer(fig, "Left panel shows each curve's quoted errors. Residual bars show Gaussian jackknife errors.",
           "The joint reference covariance and its cross-covariance with the Gaussian estimates are unavailable.")
    return fig


def window_sensitivity(scan, ref):
    table = {(int(row["tau_ref"]), *fit_key(row)): row for row in scan
             if row["method"] == "full_gevp" and row["status"] == "ok"}
    fig = page("Window and GEVP reference sensitivity",
               "Full Gaussian basis  |  Correlated constant fits  |  Difference from the tabulated qX reference")
    axes = fig.subplots(1,3)
    fig.subplots_adjust(left=.076,right=.95,top=.748,bottom=.31,wspace=.25)
    for j, r in enumerate(FOCUS_RADII):
        ax = axes[j]
        value, error = ref[r]
        ax.set_title(rf"$r/a={r}$", fontsize=12, weight="bold", pad=11)
        ax.axhspan(-error,error,color="#e5eaf1",zorder=0)
        ax.axhline(0,color=GRAY,lw=.75)
        ax.axvline(2.5,color="#d6dde5",lw=.8)
        for ref_time,color,offset in zip(REFERENCES,REF_COLORS,(-.23,-.077,.077,.23)):
            for i,(first,last) in enumerate(WINDOWS):
                row = table[ref_time,r,first,last]
                face = color if float(row["p_gaussian_approx"]) >= .05 else "white"
                ax.errorbar(i+offset,float(row["aE"])-value,yerr=float(row["jackknife_se"]),
                            fmt="o",color=color,mfc=face,ms=5,elinewidth=1.0,capsize=2)
        ax.set(xlim=(-.46,3.46),ylim=(-.005,.011),xticks=range(4),
               xticklabels=[f"[{a},{b}]" for a,b in WINDOWS],xlabel="Window of adjacent-ratio starts")
        ax.tick_params(labelsize=9)
    axes[0].set_ylabel(r"$aE_{\mathrm{fit}}-aV_{\mathrm{qX}}$")
    handles = [Line2D([],[],c=color,marker="o",ls="none",label=str(t)) for color,t in zip(REF_COLORS,REFERENCES)]
    fig.legend(handles=handles,title=r"$\tau_{\mathrm{ref}}/a$",ncol=4,loc="upper center",
               bbox_to_anchor=(.5,.858),frameon=False,handletextpad=.25,borderpad=0)
    footer(fig,"Error bars show unblocked jackknife errors. The gray band shows the quoted pointwise reference error.",
           "Open points indicate approximate p < 0.05. The fits share configurations and overlapping windows.")
    return fig


def export(directory, name, fig):
    fig.savefig(directory / f"{name}.png", dpi=180, metadata={"Software": "Matplotlib"})
    vector = StringIO()
    fig.savefig(vector, format="svg", dpi=180, metadata={"Date": None})
    (directory / f"{name}.svg").write_text(
        "\n".join(line.rstrip() for line in vector.getvalue().splitlines()) + "\n"
    )
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--reference", type=Path, help="Optional qX potential table used for the comparison figures")
    parser.add_argument("--window-scan", type=Path, default=PUBLISHED/"review_inputs/plateau_window_fits.csv")
    args = parser.parse_args()
    out = args.output_dir
    radial = PUBLISHED/"radial_plateau_ref2"
    fits = {fit_key(row): row for row in rows(radial/"radial_estimates.csv")}
    rd_summary = read_json(radial/"SUMMARY.json")
    radii = rd_summary["radii"]
    energy = np.array([float(fits[r,8,15]["aE"]) for r in radii])
    cov = np.loadtxt(radial/"radial_covariance.csv",delimiter=",",skiprows=1,ndmin=2)
    if cov[:,0].tolist() != radii:
        raise ValueError("Covariance row order disagrees with the radial summary")
    cov = cov[:,1:]
    np.testing.assert_allclose(np.sqrt(np.diag(cov)),[float(fits[r,8,15]["jackknife_se"]) for r in radii])
    table = rows(PUBLISHED/"effective_energy_full71/effective_energies.csv")
    energies = {r: [row for row in table if int(row["r_over_a"]) == r and row["method"] == "full_gevp"
                    and row["tau_ref"] == "2" and row["status"] == "ok"] for r in radii}
    flat = {r: [row for row in table if int(row["r_over_a"]) == r and row["method"] == "flat"]
            for r in FOCUS_RADII}
    fixed = PUBLISHED/"fixed_projection_ref2_train8"
    fixed_meta = read_json(fixed/"SUMMARY.json")
    fixed_rows = rows(fixed/"effective_energy_comparison.csv")
    report = read_json(PUBLISHED/"review_inputs/reference_tests.json")
    ref = None
    if args.reference:
        if hashlib.sha256(args.reference.read_bytes()).hexdigest() != report["reference_sha256"]:
            raise ValueError("Reference checksum differs from the comparison in the review")
        ref = {int(r): (v,e) for r,v,e in np.loadtxt(args.reference,ndmin=2)}
        scan = rows(args.window_scan)
    out.mkdir(parents=True,exist_ok=True)
    plot_style()
    export(out,"effective_energy_early",energy_atlas(radii,energies,fits,True))
    export(out,"effective_energy_full",energy_atlas(radii,energies,fits,False))
    export(out,"gaussian_vs_flat",gaussian_vs_flat(energies,flat,fits))
    export(out,"fixed_projection_overlay",projection_page(fixed_meta,fixed_rows,False))
    export(out,"fixed_projection_paired_shifts",projection_page(fixed_meta,fixed_rows,True))
    export(out,"radial_correlation",radial_correlation(radii,energy,cov,report))
    if ref is not None:
        export(out,"window_reference_sensitivity",window_sensitivity(scan,ref))
        export(out,"radial_reference_overlay",reference_overlay(radii,energy,cov,ref,report))


if __name__ == "__main__":
    main()
