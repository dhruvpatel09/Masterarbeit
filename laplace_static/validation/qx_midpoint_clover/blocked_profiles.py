#!/usr/bin/env python3
"""Check the qX midpoint profile with matched configuration blocking."""
import argparse
import csv
from itertools import combinations
import json
from pathlib import Path
import tempfile

import numpy as np

from connected_profiles import KEYS, load_primaries
from ensemble import CONFIGS, RESULTS, HERE, validate_result

OBSERVABLES = ("E2", "B2", "S_TL")
BLOCK_SIZES = (1, 2, 5, 7)
AXES = (0, 1, 2, -1)
AXIS_PAIRS = tuple(combinations(AXES[:3], 2))
OFFSETS = tuple((u, v) for axis, u, v in KEYS if axis == -1)
RADIUS2 = np.array([u*u + v*v for u, v in OFFSETS])
SHELLS = np.unique(RADIUS2)
SHELL_MASKS = [RADIUS2 == r2 for r2 in SHELLS]
EDGE = np.array([max(abs(u), abs(v)) == 4 for u, v in OFFSETS])
CENTER = OFFSETS.index((0, 0))
COLORS = ("#187b79", "#bd5836", "#293d65")
LABELS = (r"$\Delta E^2_{\mathrm{TL}}$", r"$\Delta B^2_{\mathrm{TL}}$",
          r"$\Delta S_{\mathrm{TL}}$")


def connected(totals, count):
    loop, e2, le2, b2, lb2 = np.moveaxis(totals, -1, 0)
    if np.any(loop <= 0):
        raise ValueError("Nonpositive real loop in a jackknife sample")
    electric, magnetic = le2 / loop - e2 / count, lb2 / loop - b2 / count
    return np.stack((electric, magnetic, electric + magnetic), axis=-1)


def jackknife(values, size):
    count = len(values)
    if count % size or count // size < 2:
        raise ValueError("The input must divide into at least two equal blocks")
    total = values.sum(axis=0)
    groups = values.reshape(count // size, size, *values.shape[1:]).sum(axis=1)
    return connected(total, count), connected(total - groups, count - size)


def standard_error(replicas):
    n = len(replicas)
    return np.sqrt((n - 1) * np.mean((replicas - replicas.mean(axis=0))**2, axis=0))


def shell_average(profile):
    return np.stack([profile[..., mask, :].mean(axis=-2) for mask in SHELL_MASKS], axis=-2)


def write_table(path, header, rows):
    with path.open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def validate_reference(path, profile, errors):
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    got_keys = [tuple(int(row[key]) for key in ("axis", "du", "dv")) for row in rows]
    if len(got_keys) != len(KEYS) or set(got_keys) != set(KEYS):
        raise ValueError("The reference profile has missing or duplicate coordinates")
    by_key = dict(zip(got_keys, rows))
    for prefix, values in (("connected", profile), ("se", errors)):
        expected = [[float(by_key[key][f"{prefix}_{name}"]) for name in OBSERVABLES]
                    for key in KEYS]
        np.testing.assert_allclose(values, expected, rtol=0, atol=3e-15)


def save_figure(fig, stem):
    fig.savefig(stem.with_suffix(".svg"))
    fig.savefig(stem.with_suffix(".png"), dpi=180)


def figures(out, profile, radial, radial_error, radial_error_ratios):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.colors import TwoSlopeNorm
    from matplotlib.ticker import MaxNLocator

    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.6), constrained_layout=True)
    for k, ax in enumerate(axes):
        plane = 1e3 * profile[-1, :, k].reshape(9, 9).T
        span = np.max(np.abs(plane))
        edges = np.arange(-4.5, 5)
        image = ax.pcolormesh(edges, edges, plane, cmap="RdBu_r",
                              norm=TwoSlopeNorm(0, -span, span))
        ax.set_aspect("equal")
        ax.set(xlabel=r"$d_u/a$", title=LABELS[k], xticks=(-4, -2, 0, 2, 4),
               yticks=(-4, -2, 0, 2, 4))
        if k == 0:
            ax.set_ylabel(r"$d_v/a$")
        cb = fig.colorbar(image, ax=ax, shrink=0.81)
        cb.locator = MaxNLocator(5)
        cb.update_ticks()
        cb.set_label(r"$10^3$ × connected density")
    fig.suptitle(r"qX midpoint plane · $r/a=4$, $\tau/a=8$ · 71 configurations")
    save_figure(fig, out / "midpoint_planes")
    plt.close(fig)

    fig, axes = plt.subplots(2, 1, figsize=(8.2, 6.7), constrained_layout=True)
    ax = axes[0]
    ax.axhline(0, color="#78818a", lw=0.8)
    for k, (name, color) in enumerate(zip(LABELS, COLORS)):
        ax.errorbar(np.sqrt(SHELLS), 1e3*radial[-1, :, k],
                    yerr=1e3*radial_error[-1, :, k], fmt="o-", ms=3.5, lw=1.1,
                    capsize=2.4, color=color, label=name)
    ax.set(xlabel=r"$r_\perp/a$", ylabel=r"$10^3$ × connected density",
           title="Axis-averaged radial profiles · delete-one errors on 71 configurations")
    ax.legend(ncol=3, frameon=False)
    ax = axes[1]
    ax.axhline(1, color="#78818a", lw=0.8)
    for k, (name, color) in enumerate(zip(LABELS, COLORS)):
        for region, linestyle in ((0, "-"), (-1, "--")):
            ax.plot(BLOCK_SIZES, radial_error_ratios[:, region, k], "o",
                    ls=linestyle, ms=3.5, lw=1.1, color=color,
                    label=name if region == 0 else None)
    ax.set(xlabel="Block size (consecutive configurations)", ylabel="SE / delete-one SE",
           xticks=BLOCK_SIZES,
           title="Blocking on n100–n790 · solid: center · dashed: outer rim average")
    ax.legend(ncol=3, frameon=False)
    save_figure(fig, out / "radial_profiles_and_blocking")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=RESULTS, help="Directory with nCONFIG receipts")
    parser.add_argument("--reference", type=Path,
                        default=HERE / "results/connected_71configs/connected_profiles.csv")
    parser.add_argument("--output", type=Path, required=True, help="New analysis directory")
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a new output directory")

    receipts = [validate_result(cfg, args.input) for cfg in CONFIGS]
    for field in ("anchor_sha256", "build_manifest_sha256"):
        if len({row[field] for row in receipts}) != 1:
            raise ValueError(f"Inconsistent {field} across configurations")
    tables = [load_primaries(args.input / f"n{cfg}/midpoint_primaries.csv") for cfg in CONFIGS]
    data = np.array([[table[key] for key in KEYS] for table in tables])
    order = [KEYS.index((axis, u, v)) for axis in AXES for u, v in OFFSETS]
    full, replicas = jackknife(data, 1)
    validate_reference(args.reference, full, standard_error(replicas))
    shape = (len(AXES), len(OFFSETS), len(OBSERVABLES))
    full = full[order].reshape(shape)
    replicas = replicas[:, order].reshape((-1, *shape))
    data = data[:, order].reshape((len(CONFIGS), len(AXES), len(OFFSETS), -1))

    matched = [jackknife(data[:-1], size) for size in BLOCK_SIZES]
    matched_errors = np.array([standard_error(samples) for _, samples in matched])

    radial = shell_average(full)
    radial_samples = shell_average(replicas)
    radial_error = standard_error(radial_samples)
    region_samples = [(samples[:, -1, CENTER, :], samples[:, -1, EDGE, :].mean(axis=1))
                      for _, samples in matched]
    region_errors = np.array([[standard_error(region) for region in pair]
                              for pair in region_samples])
    rim = full[-1, EDGE, :].mean(axis=0)
    rim_error = standard_error(replicas[:, -1, EDGE, :].mean(axis=1))
    peak = full[-1, CENTER]
    peak_error = standard_error(replicas[:, -1, CENTER])

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".blocked-profiles.", dir=args.output.parent) as temp:
        out = Path(temp) / "profiles"
        out.mkdir()
        write_table(out / "radial_profiles.csv",
                    ("axis", "r_perp_squared_over_a2", "offset_count", "observable", "value", "se"),
                    ((axis, int(r2), int(mask.sum()), name, radial[a, s, k], radial_error[a, s, k])
                     for a, axis in enumerate(AXES) for s, (r2, mask) in enumerate(zip(SHELLS, SHELL_MASKS))
                     for k, name in enumerate(OBSERVABLES)))
        axis_rows = []
        for a, b in AXIS_PAIRS:
            delta = radial[a] - radial[b]
            delta_se = standard_error(radial_samples[:, a] - radial_samples[:, b])
            axis_rows.extend((a, b, int(r2), name, delta[s, k], delta_se[s, k])
                             for s, r2 in enumerate(SHELLS) for k, name in enumerate(OBSERVABLES))
        write_table(out / "axis_contrasts.csv",
                    ("axis_a", "axis_b", "r_perp_squared_over_a2", "observable", "a_minus_b", "paired_se"),
                    axis_rows)
        write_table(out / "blocking_stability.csv",
                    ("block_size", "blocks", "axis", "du", "dv", "observable", "value", "se", "se_ratio"),
                    ((size, len(CONFIGS[:-1]) // size, axis, u, v, name, matched[i][0][a, j, k],
                      matched_errors[i, a, j, k], matched_errors[i, a, j, k] / matched_errors[0, a, j, k])
                     for i, size in enumerate(BLOCK_SIZES) for a, axis in enumerate(AXES)
                     for j, (u, v) in enumerate(OFFSETS) for k, name in enumerate(OBSERVABLES)))
        write_table(out / "blocking_regions.csv",
                    ("block_size", "region", "observable", "value", "se", "se_ratio"),
                    ((size, region, name, value[k], region_errors[i, j, k],
                      region_errors[i, j, k] / region_errors[0, j, k])
                     for i, size in enumerate(BLOCK_SIZES)
                     for j, (region, value) in enumerate((
                         ("center", matched[i][0][-1, CENTER]), ("outer_rim", matched[i][0][-1, EDGE].mean(axis=0))))
                     for k, name in enumerate(OBSERVABLES)))
        summary = dict(
            configurations=list(CONFIGS), blocking_configurations=list(CONFIGS[:-1]),
            block_sizes=list(BLOCK_SIZES), plot_errors="delete-one jackknife on the full cohort",
            outer_rim="Average of 32 offsets where max(|du|, |dv|) is 4",
            vector_conditioning="All replicas use the same frozen optimized loop vector",
            center=dict(zip(OBSERVABLES, zip(peak.tolist(), peak_error.tolist()))),
            outer_rim_average=dict(zip(OBSERVABLES, zip(rim.tolist(), rim_error.tolist()))),
            center_and_rim_fields=["value", "se"],
            input_sha256={str(row["configuration"]): row["csv_sha256"] for row in receipts},
            **{field: receipts[0][field] for field in
               ("anchor_sha256", "build_manifest_sha256", "r_over_a", "tau", "t0", "time_midpoint", "Nv", "piter")})
        (out / "profile_checks.json").write_text(json.dumps(summary, indent=2) + "\n")
        figures(out, full, radial, radial_error, region_errors / region_errors[0])
        out.rename(args.output)
    print(f"Wrote midpoint profile checks to {args.output}")


if __name__ == "__main__":
    main()
