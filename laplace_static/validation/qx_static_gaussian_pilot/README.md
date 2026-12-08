# Central qX Gaussian matrix pilot

Measure the four-profile matrix at source time 90 and sink times 90 through 122.
The original pilot used n650. Two repeats use n170 and the recovered n640.
Each configuration supplies both the first-40 and the full-100 mode sums.
Use spatial separations 4, 12, 24 and 32, all three positive lattice axes and their average.
The archived flat diagonals at these distances provide a pointwise regression test.

The direct weight of mode i in a spatial endpoint kernel is
`g(lambda_i) = exp(-0.5 * ((lambda_i - 0.010) / sigma)^2)`.
The four widths in lattice units are 0.004, 0.007, 0.010 and 0.040.
Each source mode uses its eigenvalue at time 90 and each sink mode its eigenvalue at the physical sink time.
One weight at each endpoint gives the product g_source(lambda_i) g_sink(lambda_j) in the correlator.
The columns `src` and `sink` name the ordered operators. The `flat,flat` row applies unit weight to the same retained modes.
Every measured complex entry, including both off-diagonal orientations, is recorded as computed.

Each job audits all 3,300 eigenpairs on the 33 slices, compares the eigenvalues to the published audit for that configuration,
and uses the existing open-time temporal HYP transport at projection iteration 10.
It computes both cutoffs in a single pass over the modes and checks site samples against independent double sums.
The collector checks each archived flat diagonal on every axis and average, the three periodic translations,
the half-box imaginary parts, temporal link diagnostics, and equal-time Hermiticity and positivity
within numerical tolerances. At positive separations the raw matrices retain their full complex values.

Run the two repeats from the repository root on SuperMUC.

```bash
p=laplace_static/validation/qx_static_gaussian_pilot
python3 "$p/test_pilot.py" -v
python3 "$p/pilot.py" inputs --cfg 170
python3 "$p/pilot.py" inputs --cfg 640
bash "$p/build.sh"
sbatch --parsable --array=0-1%2 "$p/submit.sh"
```

Array index 0 measures n170 and index 1 measures n640. Each uses eight nodes and writes its checked
`SUMMARY.json` and `correlators.csv` under `repeats/n170/` or `repeats/n640/`. The completed
n650 measurement is in `results/`. An ordinary single-job submission runs the n650 entry point.
The shared executable is in `build_central/`. Each job has a separate lock and attempt directory
under `runs/`. A retry validates an existing result before reusing it.
Each CSV contains 16,896 ordered Gaussian entries and 1,056 flat controls.
Job 5961383 in `laplace_static/analysis/qx_static_matrix_pilot/inputs/` supplies the central audit,
the saved-mode paths and the per-axis and axis-averaged flat controls for each configuration.
On n650 its 3,300 eigenvalues and 1,056 flat controls match the archived source-time replay used
for the original Gaussian run.

Run `python3 "$p/pilot.py" report --cfg 170` or substitute 640 or 650 to inspect an individual result.
With NumPy the report includes the spectrum and condition number of each normalized equal-time matrix.
Once all three are present, `python3 "$p/compare.py"` also compares single-width omissions and counts
adjacent positive real diagonal entries starting at times 8 through 31. Its endpoint percentages use
each diagonal's own equal-time value. Single-configuration signs and metric spectra guide comparisons
of bases. Energy estimates and fit windows require ensemble correlators and uncertainties.

## Reproduce the Gaussian projection diagnostics

Run from the repository root with Python 3.10 or newer and NumPy. Both
commands read the three checked pilot correlator tables already in this
directory (n650) and under `repeats/` (n170 and n640). They need no Slurm job.

```bash
p=laplace_static/validation/qx_static_gaussian_pilot
out=$(mktemp -d)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B "$p/qx_gaussian_gevp.py" \
    --output "$out/qx_gaussian_gevp.csv"
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B "$p/qx_gaussian_svd.py" \
    --output "$out/qx_gaussian_svd.csv"
printf 'Pilot tables written to %s\n' "$out"
```

The GEVP script compares the full basis and the two single-width omissions,
on the pooled sample and on each held-out configuration. It writes 8,832
rows. The SVD script compares the full basis, omission of width 0.010, and
rank-three SVD at separations 24 and 32 with 100 retained modes. It writes
2,208 rows and uses common usable adjacent ratios when printing energy
shifts. Both fix the projection vector at training separation 8 and vary
the GEVP reference among 0, 2, 4 and 6. These are three-configuration
diagnostics. The full-cohort comparison lives in
[`qx_static_gaussian_ensemble`](../qx_static_gaussian_ensemble/).

The [pilot figure index](figures/pilot_review/README.md) preserves selected
pilot and hard-cutoff review figures with their original PDF provenance.
