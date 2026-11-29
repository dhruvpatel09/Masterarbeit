#!/usr/bin/env python3
"""Compare fixed-vector GEVP effective energies from the central qX Gaussian pilot."""

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path
import sys

import numpy as np


PILOT_DIR = Path("laplace_static/validation/qx_static_gaussian_pilot")
BASIS_OMISSIONS = {"full": None, "omit_007": "g007", "omit_010": "g010"}
REFERENCE_TIMES = (0, 2, 4, 6)
TRAIN_TIME = 8
COMPARISON_REFERENCE = 2
RELATIVE_METRIC_FLOOR = 1e-10
ENERGY_TIMES = np.arange(9, 32)


@dataclass
class Projection:
    status: str
    metric_min: float
    metric_condition: float
    reference_antihermitian: float
    training_antihermitian: float
    gap: float = np.nan
    residual: float = np.nan
    values: np.ndarray | None = None

    def energies(self):
        energies = np.full(ENERGY_TIMES.shape, np.nan)
        if self.values is not None:
            left = self.values[ENERGY_TIMES].real
            right = self.values[ENERGY_TIMES + 1].real
            valid = (left > 0) & (right > 0)
            energies[valid] = np.log(left[valid]) - np.log(right[valid])
        return energies


def read_matrix(path, cfg, source, radii, cutoffs, times, profiles):
    """Use the saved axis average and retain both orientations of the complex matrix."""
    matrices = {
        (radius, cutoff): np.full((len(times), len(profiles), len(profiles)), np.nan, complex)
        for radius in radii for cutoff in cutoffs
    }
    indices = {profile: i for i, profile in enumerate(profiles)}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["axis"] != "-1" or (row["src"], row["sink"]) == ("flat", "flat"):
                continue
            t = int(row["tau"])
            key = int(row["R"]), int(row["Nv"])
            if (
                t not in times or key not in matrices or int(row["cfg"]) != cfg
                or int(row["t0"]) != source or int(row["t1"]) != source+t
                or int(row["Nsrc"]) != 3*64**3
            ):
                raise ValueError(f"{path}: inconsistent axis-averaged row {key}, tau={t}")
            i, j = indices[row["src"]], indices[row["sink"]]
            value = complex(float(row["re"]), float(row["im"]))
            matrix = matrices[key]
            if np.isfinite(matrix[t, i, j]) or not np.isfinite(value):
                raise ValueError(f"{path}: duplicate or nonfinite value {key}, tau={t}, ({i},{j})")
            matrix[t, i, j] = value
    if any(not np.isfinite(matrix).all() for matrix in matrices.values()):
        raise ValueError(f"{path}: incomplete axis-averaged matrices on n{cfg}")
    return matrices


def hermitian(matrix):
    return (matrix + matrix.conj().T)/2


def antihermitian_fraction(matrix):
    denominator = np.linalg.norm(matrix)
    return float(np.linalg.norm((matrix - matrix.conj().T)/2)/denominator) if denominator else 0.0


def project(training, evaluation, reference):
    scale_sq = np.diag(training[0]).real
    if np.any(scale_sq <= 0):
        return Projection("nonpositive_equal_time_diagonal", np.nan, np.inf, np.nan, np.nan)
    scale = np.sqrt(scale_sq)
    divisor = np.outer(scale, scale)
    metric_raw = training[reference]/divisor
    anchor_raw = training[TRAIN_TIME]/divisor
    metric = hermitian(metric_raw)
    anchor = hermitian(anchor_raw)
    m, u = np.linalg.eigh(metric)
    info = Projection(
        "ok", float(m[0]), float(m[-1]/m[0]) if m[0] > 0 else np.inf,
        antihermitian_fraction(metric_raw), antihermitian_fraction(anchor_raw),
    )
    if m[0] <= 0:
        info.status = "indefinite_reference_metric"
        return info
    if m[0] <= RELATIVE_METRIC_FLOOR*m[-1]:
        info.status = "near_singular_reference_metric"
        return info

    whiten = u/np.sqrt(m)
    eigenvalues, vectors = np.linalg.eigh(hermitian(whiten.conj().T @ anchor @ whiten))
    leading = eigenvalues[-1]
    normalized_vector = whiten @ vectors[:, -1]
    info.gap = float((leading - eigenvalues[-2])/max(abs(leading), np.finfo(float).tiny))
    residual = anchor @ normalized_vector - leading*(metric @ normalized_vector)
    normalization = (np.linalg.norm(anchor) + abs(leading)*np.linalg.norm(metric))*np.linalg.norm(normalized_vector)
    info.residual = float(np.linalg.norm(residual)/normalization) if normalization else 0.0
    if leading <= 0:
        info.status = "nonpositive_leading_training_eigenvalue"
        return info
    if info.residual > 1e-9:
        info.status = "large_solver_residual"
        return info
    vector = normalized_vector/scale
    info.values = np.einsum("i,tij,j->t", vector.conj(), evaluation, vector, optimize=True)
    return info


def analyze(cases, profiles):
    for radius, cutoff in next(iter(cases.values())):
        data = np.stack([matrices[radius, cutoff] for matrices in cases.values()])
        for basis, omitted in BASIS_OMISSIONS.items():
            selected = [i for i, name in enumerate(profiles) if name != omitted]
            submatrices = data[:, :, selected][:, :, :, selected]
            mean = submatrices.mean(axis=0)
            for reference in REFERENCE_TIMES:
                key = radius, cutoff, basis, reference
                yield (*key, "pooled"), project(mean, mean, reference)
                for i, cfg in enumerate(cases):
                    training = submatrices[np.arange(len(cases)) != i].mean(axis=0)
                    yield (*key, f"held_out_n{cfg}"), project(training, submatrices[i], reference)


def scalar_summary(values):
    values = values[np.isfinite(values)]
    return f"{np.median(values):.5f} ({len(values)})" if values.size else "-- (0)"


def print_comparison(projections):
    pooled = {key[:-1]: val for key, val in projections.items() if key[-1] == "pooled"}
    energies = {key: val.energies() for key, val in pooled.items()}
    print(f"Training tau/a={TRAIN_TIME}. Reference times tau_ref/a={REFERENCE_TIMES}.")
    print(f"Direct basis and cutoff contrasts use tau_ref/a={COMPARISON_REFERENCE}.")
    print("Medians are over adjacent time pairs. Parentheses give the number of usable pairs.")
    print("Ref span uses pairs valid at all four references. Each contrast uses matched times.")
    for start, end in ((9, 15), (16, 23), (24, 31)):
        mask = (ENERGY_TIMES >= start) & (ENERGY_TIMES <= end)
        print(f"\nPooled fixed-vector energies, tau/a={start}..{end}")
        print(f"{'r/a':>3} {'Nv':>4} {'basis':<9} {'E_eff':>14} {'ref span':>14} {'|vs full|':>14} {'|vs Nv100|':>14}")
        for (radius, cutoff, basis, reference), current in energies.items():
            if reference != COMPARISON_REFERENCE:
                continue
            across = np.stack([energies[radius, cutoff, basis, t][mask] for t in REFERENCE_TIMES])
            span = np.ptp(across, axis=0)
            current = current[mask]
            full = energies[radius, cutoff, "full", reference][mask]
            nv100 = energies[radius, 100, basis, reference][mask]
            basis_delta = scalar_summary(np.abs(current-full)) if basis != "full" else "--"
            cutoff_delta = scalar_summary(np.abs(current-nv100)) if cutoff != 100 else "--"
            print(f"{radius:3d} {cutoff:4d} {basis:<9} {scalar_summary(current):>14} "
                  f"{scalar_summary(span):>14} {basis_delta:>14} {cutoff_delta:>14}")
    failures = [f"r={r}, Nv={n}, {b}, ref={t}: {p.status}"
                for (r, n, b, t), p in pooled.items() if p.status != "ok"]
    print(f"\nPooled GEVPs accepted {len(pooled)-len(failures)}/{len(pooled)}.")
    for failure in failures:
        print(f"  {failure}")
    holdouts = [value for key, value in projections.items() if key[-1] != "pooled"]
    print(f"Held-out GEVPs accepted {sum(p.status == 'ok' for p in holdouts)}/{len(holdouts)}.")


def write_csv(path, projections):
    with path.open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow((
            "r_over_a", "Nv", "basis", "tau_ref", "sample", "tau_train", "tau",
            "projected_real", "projected_imag", "next_real", "next_imag", "aE_eff",
            "status", "metric_min_eig", "metric_condition", "anchor_relative_gap",
            "eigen_residual", "reference_rel_antihermitian", "anchor_rel_antihermitian",
        ))
        for key, projection in projections.items():
            energies = projection.energies()
            values = projection.values
            for i, tau in enumerate(ENERGY_TIMES):
                pair = ("",)*4 if values is None else (
                    values[tau].real, values[tau].imag, values[tau+1].real, values[tau+1].imag,
                )
                status = projection.status
                if status == "ok" and not np.isfinite(energies[i]):
                    status = "nonpositive_projected_pair"
                writer.writerow((
                    *key, TRAIN_TIME, tau, *pair, energies[i] if np.isfinite(energies[i]) else "",
                    status, projection.metric_min, projection.metric_condition, projection.gap,
                    projection.residual, projection.reference_antihermitian, projection.training_antihermitian,
                ))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path.cwd(), help="Masterarbeit checkout")
    parser.add_argument("--output", type=Path, help="Write the detailed comparison to a new CSV")
    args = parser.parse_args()
    sys.path.insert(0, str(args.repo.resolve()/PILOT_DIR))
    from inputs import CONFIGURATIONS, CUTS, PROFILES, RADII, T0, TAUS
    from pilot import checked_results, result_dir

    cases = {}
    for cfg in CONFIGURATIONS:
        checked_results(cfg)
        cases[cfg] = read_matrix(result_dir(cfg)/"correlators.csv", cfg, T0, RADII, CUTS, TAUS, PROFILES)
    projections = dict(analyze(cases, PROFILES))
    if args.output is not None:
        write_csv(args.output, projections)
        print(f"Detailed projected correlators and effective energies written to {args.output}.")
    print_comparison(projections)


if __name__ == "__main__":
    main()
