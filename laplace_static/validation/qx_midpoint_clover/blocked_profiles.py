#!/usr/bin/env python3
"""Check the qX midpoint profile with matched configuration blocking."""
import argparse
import csv
from hashlib import sha256
from io import StringIO
from itertools import combinations
import json
from pathlib import Path
import tempfile

import numpy as np

from connected_profiles import FIELDS, KEYS, TRACE_FIELDS, load_primaries
from ensemble import CONFIGS, HERE, RESULTS, TRACE_RESULTS, validate_result

OBSERVABLES = ("E2", "B2", "S_TL")
TRACE_OBSERVABLES = ("E2_trace", "B2_trace", "S_trace")
RAW_OBSERVABLES = ("E2_raw", "B2_raw", "S_raw")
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
TRACE_LABELS = (r"$\Delta E^2_{\mathrm{trace}}$", r"$\Delta B^2_{\mathrm{trace}}$",
                r"$\Delta S_{\mathrm{trace}}$")
PUBLISHED_BASELINE = HERE / "published/connected_71configs"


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


def relative_errors(errors):
    return np.divide(errors, errors[0], out=np.full_like(errors, np.nan), where=errors[0] > 0)


def shell_average(profile):
    return np.stack([profile[..., mask, :].mean(axis=-2) for mask in SHELL_MASKS], axis=-2)


def write_table(path, header, rows):
    with path.open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def validate_reference(path, profile, errors, observables=OBSERVABLES):
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    got_keys = [tuple(int(row[key]) for key in ("axis", "du", "dv")) for row in rows]
    if len(got_keys) != len(KEYS) or set(got_keys) != set(KEYS):
        raise ValueError("The reference profile has missing or duplicate coordinates")
    if any(int(row["configurations"]) != len(CONFIGS) for row in rows):
        raise ValueError("The reference profile uses a different cohort size")
    by_key = dict(zip(got_keys, rows))
    for prefix, values in (("connected", profile), ("se", errors)):
        expected = [[float(by_key[key][f"{prefix}_{name}"]) for name in observables]
                    for key in KEYS]
        np.testing.assert_allclose(values, expected, rtol=0, atol=3e-15)


def save_figure(fig, stem):
    svg = StringIO()
    fig.savefig(svg, format="svg")
    lines = (line.rstrip() for line in svg.getvalue().splitlines())
    stem.with_suffix(".svg").write_text("\n".join(lines) + "\n", encoding="utf-8")
    fig.savefig(stem.with_suffix(".png"), dpi=180)


def figures(out, profile, radial, radial_error, radial_error_ratios, with_trace=False):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.colors import TwoSlopeNorm
    from matplotlib.ticker import MaxNLocator

    labels = TRACE_LABELS if with_trace else LABELS
    exponent = 5 if with_trace else 3
    multiplier = 10**exponent
    quantity = "full minus traceless" if with_trace else "connected density"
    units = rf"$10^{exponent}$ × {quantity}"
    title = "qX midpoint trace correction" if with_trace else "qX midpoint plane"
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.6), constrained_layout=True)
    for k, ax in enumerate(axes):
        plane = multiplier * profile[-1, :, k].reshape(9, 9).T
        span = np.max(np.abs(plane)) or 1.
        edges = np.arange(-4.5, 5)
        image = ax.pcolormesh(edges, edges, plane, cmap="RdBu_r",
                              norm=TwoSlopeNorm(0, -span, span))
        ax.set_aspect("equal")
        ax.set(xlabel=r"$d_u/a$", title=labels[k], xticks=(-4, -2, 0, 2, 4),
               yticks=(-4, -2, 0, 2, 4))
        if k == 0:
            ax.set_ylabel(r"$d_v/a$")
        cb = fig.colorbar(image, ax=ax, shrink=0.81)
        cb.locator = MaxNLocator(5)
        cb.update_ticks()
        cb.set_label(units)
    fig.suptitle(title + r" · $r/a=4$, $\tau/a=8$ · 71 configurations")
    save_figure(fig, out / "midpoint_planes")
    plt.close(fig)

    fig, axes = plt.subplots(2, 1, figsize=(8.2, 6.7), constrained_layout=True)
    ax = axes[0]
    ax.axhline(0, color="#78818a", lw=0.8)
    for k, (name, color) in enumerate(zip(labels, COLORS)):
        ax.errorbar(np.sqrt(SHELLS), multiplier*radial[-1, :, k],
                    yerr=multiplier*radial_error[-1, :, k], fmt="o-", ms=3.5, lw=1.1,
                    capsize=2.4, color=color, label=name)
    ax.set(xlabel=r"$r_\perp/a$", ylabel=units,
           title="Axis-averaged radial profiles · delete-one errors on 71 configurations")
    ax.legend(ncol=3, frameon=False)
    ax = axes[1]
    ax.axhline(1, color="#78818a", lw=0.8)
    for k, (name, color) in enumerate(zip(labels, COLORS)):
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
    parser.add_argument("--input", type=Path, help="Directory with nCONFIG receipts")
    parser.add_argument("--reference", type=Path, help="Independent delete-one profile CSV")
    parser.add_argument("--with-trace", action="store_true", help="Block the paired full-minus-traceless profile")
    parser.add_argument("--output", type=Path, required=True, help="New analysis directory")
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a new output directory")

    inputs = args.input or (TRACE_RESULTS if args.with_trace else RESULTS)
    reference_name = "trace_control_71configs" if args.with_trace else "connected_71configs"
    reference = args.reference or HERE / "results" / reference_name / "connected_profiles.csv"
    receipts = [validate_result(cfg, inputs) for cfg in CONFIGS]
    for field in ("anchor_sha256", "build_manifest_sha256"):
        if len({row[field] for row in receipts}) != 1:
            raise ValueError(f"Inconsistent {field} across configurations")
    fields = FIELDS + TRACE_FIELDS if args.with_trace else FIELDS
    tables = [load_primaries(inputs / f"n{cfg}/midpoint_primaries.csv", fields) for cfg in CONFIGS]
    data = np.array([[table[key] for key in KEYS] for table in tables])
    order = [KEYS.index((axis, u, v)) for axis in AXES for u, v in OFFSETS]
    full, replicas = jackknife(data[..., :len(FIELDS)], 1)
    validate_reference(reference, full, standard_error(replicas))
    observables = OBSERVABLES
    provenance = {}
    if args.with_trace:
        baseline_meta = json.loads((PUBLISHED_BASELINE / "SUMMARY.json").read_text())
        if (baseline_meta["configurations"] != list(CONFIGS)
                or baseline_meta["anchor_sha256"] != receipts[0]["anchor_sha256"]):
            raise ValueError("Trace run differs from the published traceless measurement cohort or anchor")
        baseline = PUBLISHED_BASELINE / "connected_profiles.csv"
        validate_reference(baseline, full, standard_error(replicas))
        data = np.concatenate((data[..., :1], data[..., len(FIELDS):]), axis=-1)
        shift, shift_replicas = jackknife(data, 1)
        validate_reference(reference, shift, standard_error(shift_replicas), TRACE_OBSERVABLES)
        validate_reference(reference, full + shift, standard_error(replicas + shift_replicas), RAW_OBSERVABLES)
        full, replicas = shift, shift_replicas
        observables = TRACE_OBSERVABLES
        provenance = {
            "observable": "Full minus traceless, evaluated from the trace primaries in each replica",
            "paired_profile_sha256": sha256(reference.read_bytes()).hexdigest(),
            "traceless_baseline_sha256": sha256(baseline.read_bytes()).hexdigest(),
        }
    shape = (len(AXES), len(OFFSETS), len(observables))
    full = full[order].reshape(shape)
    replicas = replicas[:, order].reshape((-1, *shape))
    data = data[:, order].reshape((len(CONFIGS), len(AXES), len(OFFSETS), -1))

    matched = [jackknife(data[:-1], size) for size in BLOCK_SIZES]
    matched_errors = np.array([standard_error(samples) for _, samples in matched])
    matched_ratios = relative_errors(matched_errors)

    radial = shell_average(full)
    radial_samples = shell_average(replicas)
    radial_error = standard_error(radial_samples)
    region_samples = [(samples[:, -1, CENTER, :], samples[:, -1, EDGE, :].mean(axis=1))
                      for _, samples in matched]
    region_errors = np.array([[standard_error(region) for region in pair]
                              for pair in region_samples])
    region_ratios = relative_errors(region_errors)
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
                     for k, name in enumerate(observables)))
        axis_rows = []
        for a, b in AXIS_PAIRS:
            delta = radial[a] - radial[b]
            delta_se = standard_error(radial_samples[:, a] - radial_samples[:, b])
            axis_rows.extend((a, b, int(r2), name, delta[s, k], delta_se[s, k])
                             for s, r2 in enumerate(SHELLS) for k, name in enumerate(observables))
        write_table(out / "axis_contrasts.csv",
                    ("axis_a", "axis_b", "r_perp_squared_over_a2", "observable", "a_minus_b", "paired_se"),
                    axis_rows)
        write_table(out / "blocking_stability.csv",
                    ("block_size", "blocks", "axis", "du", "dv", "observable", "value", "se", "se_ratio"),
                    ((size, len(CONFIGS[:-1]) // size, axis, u, v, name, matched[i][0][a, j, k],
                      matched_errors[i, a, j, k], matched_ratios[i, a, j, k])
                     for i, size in enumerate(BLOCK_SIZES) for a, axis in enumerate(AXES)
                     for j, (u, v) in enumerate(OFFSETS) for k, name in enumerate(observables)))
        write_table(out / "blocking_regions.csv",
                    ("block_size", "region", "observable", "value", "se", "se_ratio"),
                    ((size, region, name, value[k], region_errors[i, j, k],
                      region_ratios[i, j, k])
                     for i, size in enumerate(BLOCK_SIZES)
                     for j, (region, value) in enumerate((
                         ("center", matched[i][0][-1, CENTER]), ("outer_rim", matched[i][0][-1, EDGE].mean(axis=0))))
                     for k, name in enumerate(observables)))
        summary = dict(
            configurations=list(CONFIGS), blocking_configurations=list(CONFIGS[:-1]),
            block_sizes=list(BLOCK_SIZES), plot_errors="delete-one jackknife on the full cohort",
            outer_rim="Average of 32 offsets where max(|du|, |dv|) is 4",
            vector_conditioning="All replicas use the same frozen optimized loop vector",
            center=dict(zip(observables, zip(peak.tolist(), peak_error.tolist()))),
            outer_rim_average=dict(zip(observables, zip(rim.tolist(), rim_error.tolist()))),
            center_and_rim_fields=["value", "se"],
            input_sha256={str(row["configuration"]): row["csv_sha256"] for row in receipts},
            **{field: receipts[0][field] for field in
               ("anchor_sha256", "build_manifest_sha256", "r_over_a", "tau", "t0", "time_midpoint", "Nv", "piter")},
            **provenance)
        (out / "profile_checks.json").write_text(json.dumps(summary, indent=2) + "\n")
        figures(out, full, radial, radial_error, region_ratios, args.with_trace)
        out.rename(args.output)
    print(f"Wrote midpoint profile checks to {args.output}")


if __name__ == "__main__":
    main()
