# Central qX four-profile ensemble

Measure every ordered source and sink pair of the four Gaussian profiles
(sigma 0.004, 0.007, 0.010, 0.040, centre 0.010) using the first 100 saved modes.
The target is n100 through n800 in steps of 10. Use source time 90, separations
0 through 32 and the existing 12 long-range radii (1, 2, 4, 8, 12, 16, 20, 23,
24, 25, 28, 32). Save the complex matrix on each axis and its spatial-axis
average together with a flat Nv=100 control.

The scanner uses the central Gaussian pilot kernel and audit. Flat controls
are matched to the archived hard-cutoff ensemble on every axis and separation.
The n650 run also checks every 100-mode row shared with the earlier Gaussian
pilot. Each configuration publishes a CSV and a checksum receipt after
validation. Attempts and completed results live under this directory.

## First two jobs

Run from the Masterarbeit root on SuperMUC.

```bash
p=laplace_static/validation/qx_static_gaussian_ensemble
python3 -B "$p/campaign.py" preflight 180 650
bash "$p/build.sh"
sbatch --parsable --array=8,55%2 "$p/submit.sh"
```

Index 8 is n180 and index 55 is n650. Each allocation uses eight nodes and
64 ranks. The initial wall time is one hour, as for the central pilot.
Use the completed times to size the remaining run. Index i maps to
configuration 100 + 10*i. The preflight without arguments checks all 71 central
input sets. In particular, it checks n100 at 90 through 122 separately from
the older inventory at source 42.

```bash
python3 -B "$p/campaign.py" status 180 650
python3 -B "$p/campaign.py" preflight
```

After both jobs pass, submit the remaining ready configurations in small waves,
leaving out indices 8 and 55 and respecting the shared queue. Results are
reusable if the scanner build and output checksums still match.

## Full-cohort effective energies

Use the SuperMUC Python environment with NumPy. Collect all 71 checked outputs
before running the following pointwise diagnostic.

```bash
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 "$py" -B "$p/effective_energy.py" \
    --output "$p/results/effective_energy_full71"
```

Average the ordered complex matrices across configurations and take the
Hermitian part. Solve the full four-profile GEVP at each separation for
reference separations 0, 2, 4 and 6. Form the leading adjacent log ratios and
repeat the whole procedure on each leave-one-configuration-out mean. The CSVs
include the flat-control effective energies, validity, the leading relative
eigenvalue gap and all jackknife replicas for estimating fit covariances.
Check autocorrelation before quoting a precision estimate. Use temporal
support, plateau stability and fit quality to choose windows, then compare
with the qX reference at the same radii. The diagnostics do not select a
potential fit.

## Fixed-vector comparison

Run this analysis after collecting the same 71 configurations. Use the saved
full-cohort CSV to verify the time-dependent baseline.

```bash
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 "$py" -B "$p/projection_comparison.py" \
    --baseline "$p/results/effective_energy_full71/effective_energies.csv" \
    --output "$p/results/fixed_projection_ref2_train8"
```

At each radius, solve the full-basis GEVP with reference separation 2 and
take the leading vector at separation 8. Project every separation using that
vector, then form adjacent log ratios of the projected correlator. Re-estimate
the vector on each leave-one-configuration-out mean. This propagates the
uncertainty in the fitted vector and pairs the two estimates on the same
omitted configurations. All times in this comparison are in lattice units.

`effective_energy_comparison.csv` reports the paired difference, its jackknife
error, the leading relative gap and the squared overlap between the fixed and
time-dependent vectors in the reference metric. `window_comparison.csv`
contains correlated constant fits on [8,15], [9,16], [10,17] and [8,31].
Window bounds refer to starting times of adjacent ratios. Each method uses
its own unregularized jackknife covariance to set the GLS weights. The
difference error uses paired fit replicas with those weights held fixed.
An unfit window carries a status and its count of usable ratios.

Use `results/` for checked per-configuration measurements and intermediate
outputs. Store selected full-cohort tables and their summaries under
`published/` for review and Git history. Keep the measurement receipts
alongside the per-configuration inputs on SuperMUC. `SUMMARY.json` records the
cohort and analysis parameters and fingerprints the ordered axis-average
matrix array (little-endian complex128 in configuration, radius, time,
sink, source order) and the baseline CSV.

On a machine with Matplotlib, generate the early-window overlay and the
paired-difference plot from the comparison tables.

```bash
python3 -B "$p/plot_projection_comparison.py" "$p/results/fixed_projection_ref2_train8" \
    --output qx_fixed_projection_comparison.pdf
```

## Joint radial covariance of the full-cohort plateau

Use Python with NumPy and SciPy. The input is the full Gaussian group's
`jackknife_replicates.csv` from `effective_energy.py`. The point estimates and
the window-fit checks come from the published full-cohort tables.

```bash
p=laplace_static/validation/qx_static_gaussian_ensemble
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B "$p/radial_covariance.py" \
    --jackknife "$p/results/effective_energy_full71/jackknife_replicates.csv" \
    --output "$p/results/radial_plateau_replay"
```

The program verifies pointwise errors and reproduces the time-dependent
window fits for all 12 radii. For each window it fits the constant at each
radius using the temporal jackknife covariance. The GLS weights stay fixed
when applied to each replica. Matching the omitted configuration labels
across radii gives the joint jackknife covariance of the fitted energies.

The published `radial_plateau_ref2` directory contains the estimates for
[8,15], [9,16] and [10,17], and the covariance and matched radial jackknife
replicas for the primary [8,15] window. Covariance and replica column names
give the integer radii in lattice units. The summary records the source
inputs, fit settings and checksums.

An optional `--reference PATH` takes three columns (radius, energy and
standard error) and compares matched radii at each window, with a fixed or a
free common additive offset. The fixed-reference test conditions on the
reference central values. The diagonal-reference sensitivity adds the given
pointwise reference variances and assumes zero reference inter-radius and
cross-estimator covariance. Those are two diagnostic assumptions. A joint
test needs the covariance of the actual differences.

## Published review figures

The figures in [`published/figures`](published/figures/) have both PNG and
SVG exports. The full-cohort plots use the tables in `published/`.

| Figure | Contents | Inputs under `published/` |
|---|---|---|
| [Early effective energies](published/figures/effective_energy_early.png) and [full measured time range](published/figures/effective_energy_full.png) | Time-dependent GEVP at all 12 radii and the candidate [8,15] fit | `effective_energy_full71/`, `radial_plateau_ref2/` |
| [Gaussian versus flat](published/figures/gaussian_vs_flat.png) | Matched pointwise comparison and missing flat ratios at radii 23–25 | Same point and fit tables |
| [Window and reference-time sensitivity](published/figures/window_reference_sensitivity.png) | Four ratio windows at GEVP references 0, 2, 4 and 6 | `review_inputs/plateau_window_fits.csv`, qX reference table |
| [Fixed-vector overlay](published/figures/fixed_projection_overlay.png) and [paired shifts](published/figures/fixed_projection_paired_shifts.png) | Fixed-vector and time-dependent estimators on the same replicas | `fixed_projection_ref2_train8/` |
| [Radial reference overlay](published/figures/radial_reference_overlay.png) and [radial correlation](published/figures/radial_correlation.png) | Candidate potential, residuals, covariance and free-offset sensitivity tests | `radial_plateau_ref2/`, `review_inputs/reference_tests.json`, qX reference table for the overlay |

Regenerate the figures from the repository root with NumPy and Matplotlib:

```bash
p=laplace_static/validation/qx_static_gaussian_ensemble
out=$(mktemp -d)
python3 -B "$p/plot_review_figures.py" --output-dir "$out"
```

To regenerate the two reference overlays, add `--reference /path/to/potential_qX.dat`.
The reference table is a separately supplied input. The plotter checks it
against the SHA-256 recorded by `radial_covariance.py`. The reference tests
are sensitivity calculations with two explicit covariance assumptions.

The included window table is the 48-row subset plotted in the review. To
regenerate the full scan with NumPy and SciPy, use the effective-energy
output directory that contains both `effective_energies.csv` and
`jackknife_replicates.csv`:

```bash
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B "$p/scan_plateau_windows.py" \
    --input "$p/results/effective_energy_full71" --output "$out/window_scan.csv" \
    --radii 1 2 4 8 12 16 20 23 24 25 28 32
```

The plotter also accepts the full scan via `--window-scan`. Bounds refer to
the starting time of each adjacent-ratio effective energy. Each figure
change should accompany any changed plot inputs or generation commands.

### Paired qX reference comparison

The reference is evaluated on the same 71 configurations as the Gaussian
GEVP. The reference MAT rows are assumed to follow the order of completed
measurements in the reference log. The paired covariance comes from the
delete-one differences. A covariance with the cross terms set to zero and
leave-one-radius-out fits are included as sensitivity checks.

In the NumPy, SciPy and Matplotlib analysis environment, run this from the
repository root:

```bash
p=laplace_static/validation/qx_static_gaussian_ensemble
python3 -B "$p/matched_reference.py" \
    --jackknife "$p/results/effective_energy_full71/jackknife_replicates.csv" \
    --reference-dir /path/to/qx-reference \
    --output "$p/published/matched_reference_ref2"
```

The reference directory contains `potential_qX.dat`, `HYP2/pav_all.mat`,
and `log/qX_p2.ms10.log`. The output includes comparison, shape-fit and
covariance tables, a provenance summary, and PNG and SVG exports. The
801-configuration reference values are included for context and all shape
fits use the 71-configuration matched subset. Commit the generated summary,
tables and figures with the code used to produce them.

### Task L ground-state plateaus and profiles

Task L fixes the GEVP reference separation to 2. The provisional bounds in
`task_l_windows.csv` are inclusive starting times of adjacent ratios. Use
the Task K [8,15] fit as a control and decide whether to adopt the new windows
after reviewing the endpoint shifts, projection comparison and blocking.
Use the Gaussian diagnostics to choose windows before comparing to qX.

From the repository root, with the verified Task K energy and jackknife CSVs
and a Python environment containing NumPy, SciPy and Matplotlib:

```bash
p=laplace_static/validation/qx_static_gaussian_ensemble
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B "$p/plateau_selection.py" \
    --input "$p/results/effective_energy_full71" --output "$p/results/task_l_plateaus"
```

The output gives the selected estimates, paired changes from [8,15],
correlated endpoint variations, aligned jackknife replicas and radial
covariances of the estimates and their changes.

Use the same checkout on SuperMUC with the 71 checked configuration
directories. The vector analysis needs NumPy and uses Matplotlib only if
`--plot` is supplied. It can run as post-processing without Slurm.

```bash
p=laplace_static/validation/qx_static_gaussian_ensemble
python3 -B "$p/campaign.py" status
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B "$p/ground_state_vectors.py" \
    --training 8 --output "$p/results/task_l_vectors_ref2_train8"
```

The vector scan checks the input matrix hash and reproduces the previous
central overlaps at training separation 8. Vectors are normalized in each
sample's reference metric. The full-cohort anchor's largest coefficient
is real and positive. Replicas are phase-aligned to the full-cohort vector
at each separation. The coefficient table uses the original basis order
g004, g007, g010 and g040. In the projected correlator the source uses the
coefficients and the sink uses their complex conjugates. The anchor table
has a row for the full cohort (omitted ID 0) and each delete-one replicate.
The fixed-vector check recomputes the vector on every replica.

The blocking check reruns the time-dependent GEVP on equal groups of 1, 2,
5 and 7 stored configurations. These fits share the n100–n790 cohort and
the full-71 fit weights. The seven-configuration check has ten blocks and
is a sensitivity diagnostic. It gives no correction to the full-71 errors
until the blocking results have been reviewed.
