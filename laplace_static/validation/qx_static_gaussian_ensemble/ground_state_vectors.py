#!/usr/bin/env python3
"""Extract phase-aligned qX ground-state profile coefficients and fit checks."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import tempfile

import numpy as np

from effective_energy import gevp_basis, hermitian, load_cohort, log_ratios, mean_and_replicas
from ensemble_inputs import CONFIGS, MU, PROFILES, RADII, TAUS, WIDTHS
from plateau_selection import REFERENCE, WINDOW_TABLE, read_windows
from projection_comparison import constant_fit, jk_cov, jk_se, write_csv, write_json

PUBLISHED = Path(__file__).resolve().parent / "published/fixed_projection_ref2_train8"


def solve(matrix):
    later, transform, condition, status = gevp_basis(matrix, REFERENCE)
    if status != "ok":
        raise ValueError(f"Ground-state GEVP failed: {status}")
    eigenvalues, vectors = np.linalg.eigh(later)
    leading = eigenvalues[:, -1]
    gap = (leading - eigenvalues[:, -2]) / np.maximum(abs(leading), np.finfo(float).tiny)
    return (transform @ vectors[:, :, -1, None])[..., 0], leading, gap, condition


def phase(overlaps):
    if np.any(abs(overlaps) <= np.finfo(float).eps):
        raise ValueError("Orthogonal vectors have no common phase convention")
    return overlaps.conj() / abs(overlaps)


def leading_energies(matrix):
    _, leading, _, _ = solve(matrix)
    return log_ratios(np.r_[np.full(REFERENCE, np.nan), 1.0, leading])


def blocking_rows(samples, lo, hi, dynamic):
    # Use the same n100-to-n790 cohort at each block size. Carry the full
    # 71-config GLS weights through every block replicate.
    ones = np.ones(hi - lo + 1)
    weight = np.linalg.solve(jk_cov(dynamic[1:, lo:hi + 1]), ones)
    weight /= weight.sum()
    rows = []
    for size in (1, 2, 5, 7):
        blocks = samples[:-1].reshape(-1, size, *samples.shape[1:]).mean(axis=1)
        values = np.array([leading_energies(m)[lo:hi + 1] for m in mean_and_replicas(blocks)])
        if not np.isfinite(values).all():
            raise ValueError(f"Block size {size} contains unusable selected log ratios")
        energies = values @ weight
        rows.append((size, len(blocks), energies[0], jk_se(energies[1:])))
    return rows


def analyze(samples, training, first, last):
    matrices = hermitian(np.asarray(mean_and_replicas(samples)))
    solved = [solve(m) for m in matrices]
    vectors, leading, gaps, conditions = map(np.asarray, zip(*solved))
    metric = matrices[0, REFERENCE]
    anchor = training - REFERENCE - 1

    # Bring the phase along the full-cohort curve into the same convention.
    anchor_vector = vectors[0, anchor].copy()
    anchor_vector *= phase(anchor_vector[np.argmax(abs(anchor_vector))])
    full_overlaps = anchor_vector.conj() @ metric @ vectors[0].T
    vectors[0] *= phase(full_overlaps)[:, None]
    # Align replicas to the full-cohort vector at each separation, using the
    # full-cohort metric for the comparison. Each vector keeps its own metric norm.
    crosses = np.einsum("ti,ij,ktj->kt", vectors[0].conj(), metric, vectors[1:])
    vectors[1:] *= phase(crosses)[..., None]

    norms = np.einsum("kti,kij,ktj->kt", vectors.conj(), matrices[:, REFERENCE], vectors).real
    np.testing.assert_allclose(norms, 1, atol=2e-9, rtol=0)
    overlap = abs(np.einsum("ki,kij,ktj->kt",
                           vectors[:, anchor].conj(), matrices[:, REFERENCE], vectors))**2
    fixed = np.einsum("ki,ktij,kj->kt", vectors[:, anchor].conj(), matrices[:, REFERENCE + 1:],
                      vectors[:, anchor]).real
    np.testing.assert_allclose(fixed[:, anchor], leading[:, anchor], rtol=2e-9, atol=1e-13)
    dynamic_ratios, fixed_ratios = [np.array([
        log_ratios(np.r_[np.full(REFERENCE, np.nan), 1., row]) for row in data
    ]) for data in (leading, fixed)]
    fits = [constant_fit(data[:, first:last + 1]) for data in (dynamic_ratios, fixed_ratios)]
    if any(status != "ok" for status, _ in fits):
        raise ValueError("Selected-window fit failed: " + ", ".join(status for status, _ in fits))
    dynamic, fixed_fit = (fit for _, fit in fits)
    shift = fixed_fit[0] - dynamic[0], jk_se(fixed_fit[3] - dynamic[3])
    return (vectors, gaps, conditions, overlap, dynamic, fixed_fit, shift,
            blocking_rows(hermitian(samples), first, last, dynamic_ratios))


def draw_vectors(path, components, anchors, diagnostics, training):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    with PdfPages(path) as pdf:
        for radius in RADII:
            fig, axes = plt.subplots(2, 2, figsize=(10, 7), constrained_layout=True)
            fig.suptitle(f"Ground-state Gaussian source at r/a = {radius}")
            for profile in PROFILES:
                rows = [r for r in components if r["r_over_a"] == radius and r["profile"] == profile]
                for ax, key in zip(axes[0], ("re", "im")):
                    ax.errorbar([r["tau"] for r in rows], [r[key] for r in rows],
                                yerr=[r["se_" + key] for r in rows], fmt=".-", label=profile, lw=0.9)
            for ax, label in zip(axes[0], ("Real coefficients", "Imaginary coefficients")):
                ax.axvline(training, ls=":", color="0.5")
                ax.set(title=label, xlabel="Separation in lattice units")
            axes[0, 0].legend(frameon=False, ncol=2)
            rows = [r for r in diagnostics if r["r_over_a"] == radius]
            axes[1, 0].errorbar([r["tau"] for r in rows], [r["overlap_squared"] for r in rows],
                                yerr=[r["overlap_se"] for r in rows], fmt=".-", lw=0.9)
            axes[1, 0].set(title="Squared overlap with the fixed vector", xlabel="Separation in lattice units")
            vector = np.array([complex(r["re"], r["im"]) for r in anchors
                               if r["r_over_a"] == radius and r["omitted_configuration"] == 0])
            mode = np.linspace(0, MU + 2 * max(WIDTHS), 250)
            profile = np.exp(-0.5 * ((mode[:, None] - MU) / WIDTHS)**2) @ vector
            axes[1, 1].plot(mode, profile.real, label="Real")
            axes[1, 1].plot(mode, profile.imag, label="Imaginary")
            axes[1, 1].set(title=f"Analytic profile at separation {training}", xlabel="Laplacian eigenvalue")
            axes[1, 1].legend(frameon=False)
            pdf.savefig(fig)
            plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--training", type=int, default=8)
    parser.add_argument("--windows", type=Path, default=WINDOW_TABLE)
    parser.add_argument("--output", type=Path, required=True, help="New output directory")
    parser.add_argument("--plot", action="store_true", help="Also render the vector and profile PDF")
    args = parser.parse_args()
    if args.output.exists() or args.training not in TAUS or args.training <= REFERENCE:
        parser.error("Choose a new output and a measured post-reference training separation")
    windows = read_windows(args.windows, RADII, last_ratio=TAUS[-1] - 1)
    control = json.loads((PUBLISHED / "SUMMARY.json").read_text())
    matrices, _ = load_cohort()
    digest = hashlib.sha256(np.ascontiguousarray(matrices, dtype="<c16")).hexdigest()
    if digest != control["matrix_sha256"]:
        raise ValueError("Campaign matrices differ from the recorded 12-distance full-cohort input")
    expected = {}
    if args.training == control["training_separation"]:
        with (PUBLISHED / "effective_energy_comparison.csv").open(newline="") as stream:
            expected = {(int(row["r_over_a"]), int(row["ratio_first"])):
                        float(row["fixed_overlap_first"]) for row in csv.DictReader(stream)}

    components, anchors, diagnostics, comparisons, blocking = [], [], [], [], []
    for i, radius in enumerate(RADII):
        print(f"Analyzing r/a = {radius}", flush=True)
        try:
            result = analyze(matrices[:, i], args.training, *windows[radius])
        except ValueError as exc:
            raise ValueError(f"r/a = {radius}: {exc}") from exc
        vectors, gaps, conditions, overlap, dynamic, fixed, shift, blocks = result
        sigma_re, sigma_im = jk_se(vectors[1:].real), jk_se(vectors[1:].imag)
        sigma_overlap, sigma_gap = jk_se(overlap[1:]), jk_se(gaps[1:])
        for k, tau in enumerate(TAUS[REFERENCE + 1:]):
            if (radius, tau) in expected:
                np.testing.assert_allclose(overlap[0, k], expected[radius, tau], atol=1e-8, rtol=0)
            diagnostics.append(dict(r_over_a=radius, tau=tau, overlap_squared=overlap[0, k],
                                    overlap_se=sigma_overlap[k], relative_gap=gaps[0, k],
                                    gap_se=sigma_gap[k], metric_condition=conditions[0]))
            for j, profile in enumerate(PROFILES):
                v = vectors[0, k, j]
                components.append(dict(r_over_a=radius, tau=tau, profile=profile,
                                       re=v.real, se_re=sigma_re[k, j], im=v.imag, se_im=sigma_im[k, j]))
        for omit, vector in zip((0, *CONFIGS), vectors[:, args.training - REFERENCE - 1]):
            anchors.extend(dict(r_over_a=radius, omitted_configuration=omit, profile=profile,
                                re=v.real, im=v.imag) for profile, v in zip(PROFILES, vector))
        first, last = windows[radius]
        comparisons.append(dict(r_over_a=radius, ratio_first=first, ratio_last=last,
                                dynamic_aE=dynamic[0], dynamic_se=dynamic[1], dynamic_chi2=dynamic[2],
                                fixed_aE=fixed[0], fixed_se=fixed[1], fixed_chi2=fixed[2],
                                fixed_minus_dynamic=shift[0], paired_se=shift[1]))
        blocking.extend(dict(r_over_a=radius, block_size=size, n_blocks=count, aE=value,
                             blocked_se=error, error_ratio=error / blocks[0][3])
                        for size, count, value, error in blocks)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".profiles.", dir=args.output.parent) as tmp:
        dest = Path(tmp) / "data"
        dest.mkdir()
        for name, rows in (("components", components), ("anchor_coefficients", anchors),
                           ("vector_diagnostics", diagnostics), ("fixed_vs_dynamic", comparisons),
                           ("blocking", blocking)):
            write_csv(dest / (name + ".csv"), rows)
        if args.plot:
            draw_vectors(dest / "optimized_profiles.pdf", components, anchors, diagnostics, args.training)
        write_json(dest / "SUMMARY.json", dict(
            matrix_sha256=digest, training=args.training, reference=REFERENCE,
            configurations=CONFIGS, windows=windows, control_overlaps_verified=len(expected),
            blocking_cohort=CONFIGS[:-1], full_ensemble_row="omitted_configuration=0"))
        dest.rename(args.output)
    print(f"Wrote ground-state diagnostics to {args.output}")


if __name__ == "__main__":
    main()
