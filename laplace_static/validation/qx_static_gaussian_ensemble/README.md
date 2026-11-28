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
