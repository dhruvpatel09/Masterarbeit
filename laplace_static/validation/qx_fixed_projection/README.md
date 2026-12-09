# Fixed ground-state qX loop validation

This pilot compares the uninserted optimized loop with the corresponding
dense Gaussian matrix on n650 at spatial separation 4 and temporal
separation 8 in lattice units. It uses source time 90, sink time 98,
100 saved modes, and the same temporal HYP transport as the dense scan
with 10 projection iterations. The future insertion time for this case
is 94.

The radius-4 coefficients are the full-cohort vector trained at time
separation 8 with reference separation 2. In the dense matrix convention
the first index is the sink profile and the second is the source profile.
The optimized kernel weights the source modes with the fixed coefficients
and conjugates the coefficients at the sink. The resulting complex loop
is compared with the quadratic form of the corresponding archived matrix
on each spatial axis and on the axis average.

The scanner also reproduces the 16 ordered Gaussian pairs and the flat
control on each axis and the axis average. It uses the existing direct
double-sum checks at two sites per axis. The original dense measurement
receipts, weight table checksum and full-cohort training matrix checksum
identify the comparison inputs.

From the repository root on SuperMUC:

    p=laplace_static/validation/qx_fixed_projection
    python3 -B "$p/pilot.py" preflight
    bash "$p/build.sh"
    sbatch "$p/submit.sh"

A successful allocation writes the four complex comparisons to
results/n650/loop_comparison.csv, with provenance and the job ID in
results/n650/SUMMARY.json. Raw measurements and failed attempts remain
under runs/ for review. Use the fixed-vector comparison as the
denominator check before adding the midpoint clover observable.
