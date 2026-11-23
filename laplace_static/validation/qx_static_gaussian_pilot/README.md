# Central qX Gaussian matrix pilot

Measure the four-profile matrix on qX_p2n650 at source time 90 and sink times 90 through 122.
The two mode sums use the first 40 and all 100 saved eigenpairs on the same configuration.
Use spatial separations 4, 12, 24 and 32, all three positive lattice axes and their average.
The archived flat diagonals at these distances provide a pointwise regression test.

The direct weight of mode i in a spatial endpoint kernel is
`g(lambda_i) = exp(-0.5 * ((lambda_i - 0.010) / sigma)^2)`.
The four widths in lattice units are 0.004, 0.007, 0.010 and 0.040.
Each source mode uses its eigenvalue at time 90 and each sink mode its eigenvalue at the physical sink time.
One weight at each endpoint gives the product g_source(lambda_i) g_sink(lambda_j) in the correlator.
The columns `src` and `sink` name the ordered operators. The `flat,flat` row applies unit weight to the same retained modes.
Every measured complex entry, including both off-diagonal orientations, is recorded as computed.

The job audits all 3,300 eigenpairs on the 33 slices, compares the eigenvalues to the published n650 audit,
and uses the existing open-time temporal HYP transport at projection iteration 10.
It computes both cutoffs in a single pass over the modes and checks site samples against independent double sums.
The collector checks each archived flat diagonal on every axis and average, the three periodic translations,
the half-box imaginary parts, temporal link diagnostics, and equal-time Hermiticity and positivity
within numerical tolerances. At positive separations the raw matrices retain their full complex values.

Run the pilot from the repository root on SuperMUC.

```bash
p=laplace_static/validation/qx_static_gaussian_pilot
python3 "$p/test_pilot.py" -v
python3 "$p/pilot.py" spectrum
python3 "$p/pilot.py" inputs
bash "$p/build.sh"
sbatch --parsable "$p/submit.sh"
```

The single eight-node job publishes its checked results in `results/`.
It writes a 17,952-row CSV with 16,896 Gaussian entries and 1,056 flat controls.
Native logs, input fingerprints and the audited eigenvalue table stay under `runs/`.
A failed attempt leaves its diagnostics there. A retry reuses a completed result from the same build.
Run `python3 "$p/pilot.py" report` for the validated counts. With NumPy the report also gives
the spectrum and condition number of each axis-averaged, diagonal-normalized equal-time Gaussian matrix.
One configuration tests the implementation and metric. Ensemble uncertainties, effective energies,
and the choice of a potential fit window require additional configurations.
