# qX source-position check at 40 modes

Measure the fixed 40-mode source and sink at source time 42. Pair every measurement with the published source-90 diagonal on the same gauge configuration, at the same radius and temporal separation. Both use one temporal HYP2 step with 10 projection iterations. The source is fixed at 42 and the sink runs from 42 through 58.

The primary endpoint is the signed change at `r/a=12`, `tau/a=16`, with `r/a=4` as the short-distance control. For each configuration and radius the primary quantity is `[Re C42(tau) - Re C90(tau)] / Re C90(0)`. A negative value means the correlator is lower at source 42. A second quantity uses each source's own equal-time value to check sensitivity to normalization. The output retains both complex correlators and their signed differences at every separation. The operator has unit weights on the first 40 modes and requires no fitted coefficients.

## Configuration inventory

| Slurm index | Configurations | Use |
| --- | --- | --- |
| 0 | n170 | Recheck the focused scanner against the archived source-42 result on all 136 complex rows |
| 1 through 8 | n110, n210, n310, n410, n510, n610, n710, n800 | First eight new pairs, spread across the sequence |
| 9 through 67 | Remaining 59 ready configurations in ascending order | Complete the confirmation sample |

The three discovery cases were n170, n640 and n650. The confirmation sample contains 67 other configurations. The input check for n100 stopped at its registered slice 42. The command `python3 "$p/campaign.py" n100` inspects all 17 paths in the registered view and its recorded source. It only reads file metadata. Recovery of n100 can be assessed separately.

## SuperMUC

Run from the root of Masterarbeit.

```bash
p=laplace_static/validation/qx_static_source_t42_nv40
python3 "$p/test_followup.py" -v
bash "$p/build.sh"
sbatch --parsable --array=0-8%3 "$p/submit.sh"
```

After the first array finishes, replay the audit, calibration and paired collection.

```bash
python3 "$p/campaign.py" status first
python3 "$p/campaign.py" collect first
```

Collection requires a validated n170 calibration and every configuration in the requested sample. `results/first/` contains the 272 matched rows, the 16 endpoint rows and a summary of the eight pairs. The first batch checks execution, pairing and scale across the configuration sequence. Continue on the basis of these technical checks, irrespective of the direction of the observed differences.

```bash
sbatch --parsable --array=9-67%3 "$p/submit.sh"
# After completion
python3 "$p/campaign.py" status all
python3 "$p/campaign.py" collect all
```

The complete `results/all/` contains 2,278 matched rows and 134 endpoint rows across 67 configurations. The files `paired_correlators.csv` and `endpoints_tau16.csv` retain each pair. `SUMMARY.json` records the calibration, input reference and validated cases. Its endpoint means and sign counts are descriptive. For an ensemble uncertainty, use the paired differences and account for correlation along the gauge-configuration sequence. The three spatial axes and the 17 temporal separations within a configuration share the same gauge field.

## Acquisition and replay

The original 17-slice audit reads all 100 saved modes per slice. The focused scanner contracts the first 40 at the source and the sink and records each axis and their average at both radii. The native replay checks the physical endpoints, source counts, axis averages, equal-time diagonals, periodic round trips, HYP link diagnostics, direct and legacy contractions, and 64 rank-block contributions. The n170 calibration compares the real and imaginary components with the committed pilot table using the published diagonal tolerance.

Each task records physical input identities, its binary manifest and raw output checksums. A failed attempt can be retried with its original array index. Collection replays successful attempts, verifies the checksum of the existing source-90 reference and matches the operator and geometry on each row. Both the offline tests and the collector use the Python standard library.
