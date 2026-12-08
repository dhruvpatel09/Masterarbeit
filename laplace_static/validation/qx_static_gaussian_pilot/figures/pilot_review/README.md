# Gaussian pilot figures

These are archival exports of the single-page plots in the Gaussian pilot review.
The source PDF member names and SHA-256 checksums are recorded in
[`source_pdfs.sha256`](source_pdfs.sha256). The figures predate the 71-configuration
full Gaussian analysis.

| Figure | Review member | Analysis context |
|---|---|---|
| [Long-window reference overlay](hard_cutoff_reference_long_window.png) | 1.3 | Hard-cutoff estimates from the [radius-plateau analysis](../../../../analysis/qx_radius_plateaus_71configs) compared with the qX reference |
| [Short-window reference overlay](hard_cutoff_reference_short_windows.png) | 1.5 | Earlier hard-cutoff window checks at measured radii |
| [Matched source intervals](matched_source_intervals.png) | 1.9 | Geometry of the [source-42 pilot](../../../qx_static_source_t42) at the common separation |
| [Gaussian profiles by mode](gaussian_profiles_by_mode.png) | 2.2 | Central-slice spectrum used to choose the Gaussian profiles |
| [Equal-time conditioning](gaussian_equal_time_conditioning.png) | 2.4 | Full and width-omission diagnostics on n170, n640 and n650 |
| [Rank-three SVD comparison](rank3_svd_comparison.png) | 4.4 | Held-out pilot comparison with [the SVD analysis script](../../qx_gaussian_svd.py) |

Each figure has a PNG and an SVG with the same stem. The hard-cutoff and
SVD headings use observable labels. The source-interval export uses the
crop box of the original diagram. The remaining plot data and scales are
preserved.

Use Python with PyMuPDF and the original source archive to regenerate the
exports. The exporter locates the indexed PDF paths under a common archive
prefix and checks each PDF against its recorded SHA-256.

```bash
p=laplace_static/validation/qx_static_gaussian_pilot
python3 -B "$p/export_pilot_figures.py" /path/to/pilot_review.zip \
    --output-dir /path/to/figure-output
```

The full-cohort figures are indexed in the
[Gaussian ensemble README](../../../qx_static_gaussian_ensemble/README.md).
