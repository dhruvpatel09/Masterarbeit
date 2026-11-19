# qX source position 42

This pilot adds the absolute source time `t/a=42` to the qX position comparison on n170, n640 and n650. It measures each separation from 0 to 16, ending at slice 58. The four radii are 4, 12, 24 and 32 in lattice units. Each measurement keeps all 16 ordered source and sink pairs from the hard cutoffs 40, 60, 80 and 100, with the three spatial axes and their average. The temporal links use one HYP2 step with projection iteration count 10.

The qX reference for source-position changes comes from the existing measurements at 58, 90 and 122. The same configurations, radii, cutoffs, separations and 36 frozen source vectors enter both sides of each difference. This isolates the change of temporal position on each configuration. The sample supports inspection of the individual changes. An ensemble estimate of boundary effects needs additional configurations.

## Run on SuperMUC

Start in `Masterarbeit`. For a patch transfer, download it into this directory, apply it, and remove the transfer after the source is committed locally. The pilot source and outputs then stay in their own package directory. The project commits can travel together to Stromboli for publication.

```bash
p=laplace_static/validation/qx_static_source_t42
python3 "$p/test_pilot.py" -v
bash "$p/build.sh"
sbatch --parsable --array=0-2%3 "$p/submit.sh"
```

Each array element uses the micro partition, eight nodes, 64 MPI ranks and one thread per rank. The array indices map in order to n170, n640 and n650. The first MPI launch audits the 17 saved slices against the spatial Laplacian with the existing norm, Gram and residual tolerances. The second launch measures the correlators. Each task verifies its input identities again before writing its completion record. Raw stdout and stderr are retained under `runs/n<configuration>/job_*`. An interrupted task can be submitted again using the affected index; the runner retains its earlier attempt and reuses validated cases.

```bash
python3 "$p/pilot.py" status
python3 "$p/pilot.py" collect
```

Collection requires three validated cases from the same build. It replays their full native output, checks all 300 eigenvalues on the shared slice 58 against the previous audit, and checks every historical projected control against the published table before exporting.

| File under `results/` | Contents |
| --- | --- |
| `matrix_correlators.csv` | 13,056 measured complex matrix rows including axes and axis averages |
| `paired_matrix_changes.csv` | 612 matrix comparisons, each for one configuration, radius, separation and control |
| `paired_frozen_projections.csv` | 5,508 signed complex projection differences with both original values |
| `SUMMARY.json` | Counts, shared-slice matches, build identity, per-case audit and scan summaries, job IDs and checksums |

Matrices use sink rows and source columns. The Frobenius differences use the same fixed diagonal scale from the equal-time matrix at source 90 for both matrices. A relative matrix change is divided by the norm of its matched control. The frozen projections retain the raw real and imaginary parts, with difference defined as source 42 minus the specified control. At separation 16 the compared intervals are 42–58, 58–74, 90–106 and 122–138.

## Reproducibility

`study.py` reads the already-tracked build sources from the completed source-time pilot. `short-window.diff` adapts its scanner duration and replay geometry in a temporary build directory. The original contraction, eigenmode residual and link-diagnostic kernels are shared with the previous pilot. Direct contraction checks run at separations 0, 4, 8 and 16; rank-block reductions run at 0 and 16. The collector also checks signed axis averages, periodic round trips, half-box imaginary cancellation, endpoint file identities and the equal-time matrix.

The offline test runs with Python 3.6 or later, GCC and `patch`. It exercises the 42-to-58 transporter, the native mixed-contraction kernel, the scanner interface, damaged outputs, failed attempts and replay. Its simulated acquisitions are created in temporary directories. The SuperMUC build uses the same MPI, HDF5, qcdlib and solver setup as the completed native pilot.
