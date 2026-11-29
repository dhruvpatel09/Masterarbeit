#!/usr/bin/env python3
"""Plot the fixed-vector and time-dependent comparison from the published tables."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np


NAVY, TEAL, GRAY = "#19324f", "#007881", "#56697f"


def points(ax, rows, estimate, error, offset, color):
    selected = [row for row in rows if row[estimate] and row[error]]
    if selected:
        times = np.array([int(row["ratio_first"]) for row in selected]) + offset
        ax.errorbar(times, [float(row[estimate]) for row in selected],
                    yerr=[float(row[error]) for row in selected],
                    fmt="o", markersize=3, color=color, elinewidth=.8, capsize=1.6)


def page(summary, rows, difference):
    fig, axes = plt.subplots(3, 4, figsize=(11.7, 8.3), facecolor="white")
    fig.subplots_adjust(left=.095, right=.95, top=.803, bottom=.182, wspace=.3, hspace=.54)
    title = "Fixed-vector effective-energy shifts" if difference else "Fixed-vector and time-dependent effective energies"
    fig.text(.075, .937, title, fontsize=21, weight="bold", color=NAVY)
    label = ("71 configurations  |  Full four-profile basis  |  "
             rf"$N_v={summary['Nv']}$  |  $\tau_{{\rm ref}}/a={summary['reference_separation']}$"
             rf"  |  $\tau_\star/a={summary['training_separation']}$")
    fig.text(.075, .893, label, fontsize=10.5, color=GRAY)
    if not difference:
        handles = [Line2D([], [], color=color, marker="o", ls="none", label=name)
                   for color, name in ((NAVY, "Time-dependent"), (TEAL, "Fixed vector"))]
        fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(.064,.867),
                   ncol=2, frameon=False, handletextpad=.35, borderpad=.2)
    fig.text(.95, .844, "Vertical scales vary by radius", ha="right", color=GRAY, fontsize=9)
    for r, ax in zip(summary["radii"], axes.flat):
        selected = [row for row in rows if int(row["r_over_a"]) == r and 4 <= int(row["ratio_first"]) <= 19]
        ax.axvspan(7.5, 15.5, color="#ecf4f6", zorder=0)
        if difference:
            ax.axhline(0, color=GRAY, lw=.65)
            points(ax, selected, "fixed_minus_time_dependent", "paired_se", 0, TEAL)
        else:
            points(ax, selected, "time_dependent_aE_eff", "time_dependent_se", -.10, NAVY)
            points(ax, selected, "fixed_aE_eff", "fixed_se", .10, TEAL)
        ax.set_title(rf"$r/a={r}$", pad=5, fontsize=12, color=NAVY)
        ax.set(xlim=(3.5,19.5), xticks=(4,8,12,16,19))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
        ax.tick_params(labelsize=8, colors=GRAY, length=2.5)
        ax.grid(color="#e2e9ef", linewidth=.55)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["bottom", "left"]].set_color("#b8c5d1")
    y = r"$aE_{\rm fixed}-aE_{\rm time\ dependent}$" if difference else r"$aE_{\rm eff}$"
    fig.text(.023,.49,y,fontsize=11,rotation=90,va="center",color=NAVY)
    fig.text(.52,.123,r"Adjacent-ratio start $\tau/a$",ha="center",fontsize=11,color=NAVY)
    fig.add_artist(Line2D([.075,.95],[.103,.103],color="#b8c5d1",lw=.7,transform=fig.transFigure))
    text = ("Error bars use paired leave-one-configuration-out differences." if difference
            else "Error bars use leave-one-configuration-out replicas. Markers are slightly offset for readability.")
    fig.text(.075,.079,text,fontsize=9,color=GRAY)
    fig.text(.075,.054,"Shading marks the candidate [8,15]. Only ratios with all jackknife replicas present are drawn.",
             fontsize=9,color=GRAY)
    fig.text(.95,.054,"2" if difference else "1",ha="right",fontsize=9,color=GRAY)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    summary = json.loads((args.results / "SUMMARY.json").read_text())
    with (args.results / "effective_energy_comparison.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(summary["radii"]) != 12 or {int(row["r_over_a"]) for row in rows} != set(summary["radii"]):
        raise ValueError("Expected the 12 measured qX radii in the summary and the comparison table")
    with PdfPages(args.output, metadata={"Title": "qX fixed-vector projection comparison"}) as pdf:
        for difference in (False, True):
            fig = page(summary, rows, difference)
            pdf.savefig(fig)
            plt.close(fig)


if __name__ == "__main__":
    main()
