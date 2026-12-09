# Traceless midpoint clover insertion on qX

The n650 pilot uses the optimized fixed loop at spatial separation 4,
source time 90 and sink time 98. The clover is built on the original
gauge field. The validated temporal HYP transport is used for the loop.
The clover insertion is at time 94 and two sites along the source-to-sink
axis. The two cyclic transverse axes each have offsets from -4 through 4,
with periodic spatial wrapping.

Electric and magnetic primaries sum the squared Frobenius norms of the
traceless parts of the three time-space and the three space-space
clover field strengths, respectively. The field convention is
F = (Q - Q†)/8. The six-plane action in this convention is E2 + B2.
The raw CSV retains each translated mean E2 and B2, the complex loop
mean, and the complex inserted numerators LE2 and LB2. Its axis-average
rows pool equal source counts before any ratio. Ensemble connected
profiles require averaging these primaries across configurations before
taking ratios and subtracting the vacuum means.

The fixed-loop receipt and comparisons used at preflight are stored in
the sibling qx_fixed_projection/published/n650 directory. The run
checks the Gaussian matrix, the loop denominator, the clover trace
identity, complete transverse offsets, and the invariance of vacuum
means under spatial translations.

Run from the repository root on SuperMUC.

    p=laplace_static/validation/qx_midpoint_clover
    python3 -B "$p/measure.py" preflight
    bash "$p/build.sh"
    sbatch "$p/submit.sh"

Successful results appear in results/n650/SUMMARY.json and
results/n650/midpoint_primaries.csv. The three axis blocks and the
axis average each contain 81 rows.
