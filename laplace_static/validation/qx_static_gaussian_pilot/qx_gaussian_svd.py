#!/usr/bin/env python3
"""Compare rank-three SVD pruning with the qX retained-width basis.

Requires the measured Gaussian pilot tables in Masterarbeit and the existing
companion GEVP analysis. Uses the three leading singular vectors of the
equal-time-normalized Hermitian reference matrix on the training sample only.
The reference separation also defines the GEVP metric. The fixed-vector
energy diagnostic and training separation 8 are unchanged.
"""

import argparse
import importlib.util
from pathlib import Path
import sys

import numpy as np


def load_analysis(path):
    spec = importlib.util.spec_from_file_location("qx_gaussian_gevp", path)
    if spec is None or spec.loader is None:
        raise FileNotFoundError(path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def svd_project(analysis, training, evaluation, ref):
    scale_sq = np.diag(training[0]).real
    if np.any(scale_sq <= 0):
        return analysis.Projection("nonpositive_equal_time_diagonal", np.nan, np.inf, np.nan, np.nan)
    scale = np.sqrt(scale_sq)
    normalized_ref = analysis.hermitian(training[ref] / np.outer(scale, scale))
    modes, _, _ = np.linalg.svd(normalized_ref)
    basis = modes[:, :3] / scale[:, None]
    left = basis.conj().T
    return analysis.project(left @ training @ basis, left @ evaluation @ basis, ref)


def main():
    default_analysis = Path(__file__).resolve().with_name("qx_gaussian_gevp.py")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path.cwd())
    parser.add_argument("--analysis", type=Path, default=default_analysis)
    parser.add_argument("--output", type=Path, required=True, help="New detailed comparison CSV")
    args = parser.parse_args()
    analysis = load_analysis(args.analysis)
    sys.path.insert(0, str(args.repo.resolve() / analysis.PILOT_DIR))
    from inputs import CONFIGURATIONS, CUTS, PROFILES, RADII, T0, TAUS
    from pilot import checked_results, result_dir

    cases = {}
    for cfg in CONFIGURATIONS:
        checked_results(cfg)
        cases[cfg] = analysis.read_matrix(result_dir(cfg) / "correlators.csv", cfg, T0, RADII, CUTS, TAUS, PROFILES)

    results = {}
    selected = [i for i, profile in enumerate(PROFILES) if profile != "g010"]
    print("Nv=100, training separation 8. Median absolute energy shift vs full basis.")
    print("Both reductions use the same usable adjacent pairs as the full basis.")
    print(" r  ref  sample             window  pairs  omit 0.010  SVD rank 3")
    for radius in (24, 32):
        arrays = np.stack([matrices[radius, 100] for matrices in cases.values()])
        mean = arrays.mean(axis=0)
        samples = [("pooled", mean, mean)]
        for i, cfg in enumerate(cases):
            training = arrays[np.arange(len(cases)) != i].mean(axis=0)
            samples.append((f"held_out_n{cfg}", training, arrays[i]))
        for ref in (0, 2, 4, 6):
            for sample, training, evaluation in samples:
                full = analysis.project(training, evaluation, ref)
                omit = analysis.project(training[:, selected][:, :, selected],
                                        evaluation[:, selected][:, :, selected], ref)
                svd = svd_project(analysis, training, evaluation, ref)
                for name, projection in (("full", full), ("omit_010", omit), ("svd_rank3", svd)):
                    results[radius, 100, name, ref, sample] = projection

                full_e, omit_e, svd_e = (projection.energies() for projection in (full, omit, svd))
                common = np.isfinite(full_e) & np.isfinite(omit_e) & np.isfinite(svd_e)
                for lo, hi in ((9, 15), (16, 23), (24, 31)):
                    mask = common & (analysis.ENERGY_TIMES >= lo) & (analysis.ENERGY_TIMES <= hi)
                    n = np.count_nonzero(mask)
                    omit_shift = f"{np.median(np.abs(full_e[mask] - omit_e[mask])):.5f}" if n else "--"
                    svd_shift = f"{np.median(np.abs(full_e[mask] - svd_e[mask])):.5f}" if n else "--"
                    print(f"{radius:2} {ref:4}  {sample:<16}  {lo:2}-{hi:<2}  {n:5}  {omit_shift:>10}  {svd_shift:>10}")
    analysis.write_csv(args.output, results)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
