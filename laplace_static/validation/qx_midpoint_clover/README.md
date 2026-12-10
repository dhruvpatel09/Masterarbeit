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

## Repeat across configurations

The array uses the same geometry and frozen ground-state vector as the
n650 validation. The dense configuration index is (configuration - 100)/10.
Each task validates its saved eigenvalue table and dense Gaussian matrix
against that configuration's measurement receipt. The new n650 result is
also compared with every row of the published n650 pilot.

Run from the repository root on SuperMUC.

    p=laplace_static/validation/qx_midpoint_clover
    python3 -B "$p/ensemble.py" preflight 170 640 650 &&
    bash "$p/build.sh" --ensemble &&
    sbatch --array=7,54,55%2 "$p/submit_ensemble.sh"

The ensemble binary is built in build_ensemble/ and its results are
stored in results/ensemble/nCONFIG/. The published single-run record is
kept as the reference. The single-run build manifests refer to the source
revision used for the validation. To check the three receipts and produce a
diagnostic profile after all three pass, run the following commands.

    python3 -B "$p/ensemble.py" status 170 640 650 &&
    python3 -B "$p/connected_profiles.py" 170 640 650 \
      --output "$p/results/connected_check_3configs"

The connected profiles use ratios of configuration means and paired
delete-one errors with the same frozen vector in every sample. A
three-configuration result checks the pipeline. A physical profile
requires an ensemble and uncertainty checks for autocorrelation.

## Full-cohort profiles and blocking checks

The 71-configuration result, radial shell averages, paired spatial-axis
contrasts and blocking checks are in `published/connected_71configs/`.
The axis-average profile pools the translated primaries before the ratio.
The radial shell errors come from averaging within each jackknife replica.
The figures are available as SVG and PNG.

    p=laplace_static/validation/qx_midpoint_clover
    python3 -B "$p/ensemble.py" status {100..800..10}
    python3 -B "$p/connected_profiles.py" {100..800..10} \
      --output "$p/results/connected_71configs"
    python3 -B "$p/blocked_profiles.py" \
      --output "$p/results/connected_71configs_checks"

The point estimates and original delete-one errors use n100–n800. The
blocking comparison uses n100–n790 for every block size so that the same
70 configurations divide evenly into blocks of 1, 2, 5 and 7. Each
replica recomputes the ratio and vacuum subtraction from the remaining
configuration primaries. The block-size scan is a sensitivity check
conditional on the frozen vector.

## Paired clover trace control

The production runs retained traceless clover primaries. The optional
trace control also accumulates the trace component
`T = |Tr(F)|² / 3` and its loop-weighted numerator in each plane. It uses
the same gauge field, clover construction, fixed loop and offsets.
The full clover density is the traceless density plus this component.
The connected trace profile is the paired full-minus-traceless
difference. Its uncertainty comes from the same delete-one samples.

Run the previously validated three configurations first on SuperMUC.

    p=laplace_static/validation/qx_midpoint_clover
    python3 -B "$p/ensemble.py" preflight 170 640 650 &&
    bash "$p/build.sh" --ensemble --with-trace &&
    sbatch --array=7,54,55%2 "$p/submit_ensemble.sh" --with-trace

Once those runs finish, check the receipts and form the paired control.

    python3 -B "$p/ensemble.py" status 170 640 650 --with-trace &&
    python3 -B "$p/connected_profiles.py" 170 640 650 --with-trace \
      --output "$p/results/trace_control_3configs"

This variant uses `build_ensemble_trace/` and `results/ensemble_trace/`.
The existing traceless receipts remain usable for status and reanalysis.

Once all trace measurements are available, form the full-cohort comparison
and check the paired correction under the same configuration blocking.

    python3 -B "$p/ensemble.py" status {100..800..10} --with-trace &&
    python3 -B "$p/connected_profiles.py" {100..800..10} --with-trace \
      --output "$p/results/trace_control_71configs" &&
    python3 -B "$p/blocked_profiles.py" --with-trace \
      --output "$p/results/trace_control_71configs_checks"

The checks reproduce the published traceless profile and verify the
full and trace-only delete-one estimates against the paired profile CSV.
They form the full-minus-traceless correction on each replica from the
trace primaries using the same loop. The CSV and SVG/PNG outputs describe
the correction and its spatial and blocking uncertainty.
