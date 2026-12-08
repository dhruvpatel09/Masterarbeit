#!/usr/bin/env python3
"""Prepare the isolated Task L4 dense-radius campaign from the Task L ensemble."""
from pathlib import Path
import tempfile

VALIDATION = Path("laplace_static/validation")
BASE = VALIDATION / "qx_static_gaussian_ensemble"
DENSE = VALIDATION / "qx_static_gaussian_dense"


def replace(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"Unexpected ensemble template near {old!r}")
    return text.replace(old, new, 1)


def inputs(source):
    source = replace(source, "RADII = (1, 2, 4, 8, 12, 16, 20, 23, 24, 25, 28, 32)",
                     "CONTROL_RADII = (1, 2, 4, 8, 12, 16, 20, 23, 24, 25, 28, 32)\n"
                     "RADII = tuple(range(1, 33))")
    source = replace(source, "product(CONFIGS, TAUS, RADII, AXES)",
                     "product(CONFIGS, TAUS, CONTROL_RADII, AXES)")
    source = replace(source, "product(TAUS,RADII,AXES)", "product(TAUS,CONTROL_RADII,AXES)")
    # The archived flat replay covers the original radii only. The other
    # radii retain the independent mode-pair checks in the scanner.
    return replace(
        source, '        (dest / name).write_text(text)',
        '''        if name == "checks.py":
            text = replace_once(text, """            ref = refs[t,r,a,c]
            legacy.near(z.real,ref.real)
            legacy.near(z.imag,ref.imag)
            max_difference = max(max_difference,abs(z-ref))""",
                """            ref = refs.get((t,r,a,c))
            if ref is not None:
                legacy.near(z.real,ref.real)
                legacy.near(z.imag,ref.imag)
                max_difference = max(max_difference,abs(z-ref))""")
            text = replace_once(text, "len(rows)-len(refs), flat_controls=len(refs)",
                                "len(rows)-len(TAUS)*len(RADII)*len(AXES), "
                                "flat_controls=len(TAUS)*len(RADII)*len(AXES), flat_reference_rows=len(refs)")
        (dest / name).write_text(text)''')


OVERLAP = '''def overlap_archive(cfg):
    folder = HERE.parent / "qx_static_gaussian_ensemble/results" / ("n%d" % cfg)
    receipt = study.read(folder / "SUMMARY.json")
    table = folder / "correlators.csv"
    expected = dict(configuration=cfg, t0=T0, tau=list(TAUS), radii=list(CONTROL_RADII),
                    retained=list(CUTS), mu=MU, widths=list(WIDTHS), piter=10)
    if (any(receipt.get(k) != v for k, v in expected.items())
            or receipt["csv_sha256"] != study.digest(table)):
        raise ValueError("Invalid baseline for dense-radius overlap n%d" % cfg)
    with table.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    archive = {row_key(row): row for row in rows}
    if len(rows) != OVERLAP_ROWS or len(archive) != OVERLAP_ROWS:
        raise ValueError("Incomplete baseline overlap n%d" % cfg)
    return archive


def compare_overlap(cfg, rows):
    archived = overlap_archive(cfg)
    maximum = 0.
    for row in rows:
        if int(row["R"]) not in CONTROL_RADII:
            continue
        old = archived.pop(row_key(row))
        for key in ("cfg", "t0", "t1", "Nsrc"):
            if str(row[key]) != old[key]:
                raise ValueError("Overlap metadata differs for n%d: %s" % (cfg, key))
        new = complex(float(row["re"]), float(row["im"]))
        previous = complex(float(old["re"]), float(old["im"]))
        legacy.near(new.real, previous.real)
        legacy.near(new.imag, previous.imag)
        maximum = max(maximum, abs(new - previous))
    if archived:
        raise ValueError("Missing baseline overlap rows")
    return maximum


'''


def campaign(source):
    source = replace(source, "AXES, CALIBRATION, CONFIGS, CUTS", "AXES, CALIBRATION, CONFIGS, CONTROL_RADII, CUTS")
    source = replace(source, "GAUSSIAN_ROWS = FLAT_ROWS * len(PROFILES)**2",
                     "GAUSSIAN_ROWS = FLAT_ROWS * len(PROFILES)**2\n"
                     "FLAT_REFERENCE_ROWS = len(TAUS)*len(CONTROL_RADII)*len(AXES)\n"
                     "OVERLAP_ROWS = FLAT_REFERENCE_ROWS*(len(PROFILES)**2+1)")
    source = replace(source, "def checked(cfg):", OVERLAP + "def checked(cfg):")
    source = replace(source, '            or rec["audit"]["modes"]',
                     '            or rec["checks"]["flat_reference_rows"] != FLAT_REFERENCE_ROWS\n'
                     '            or rec["overlap_control_rows"] != OVERLAP_ROWS\n'
                     '            or rec["audit"]["modes"]')
    source = replace(source, '        inputs = physical(cfg)\n',
                     '        inputs = physical(cfg)\n        overlap_archive(cfg)\n')
    source = replace(source, 'at 12 radii', 'at 32 radii')
    source = replace(source, '        pilot_rows = compare_calibration(rows)',
                     '        overlap_difference = compare_overlap(cfg, rows)\n'
                     '        pilot_rows = compare_calibration(rows)')
    source = replace(source, '                       job_id=job, attempt=attempt.name,',
                     '                       overlap_control_rows=OVERLAP_ROWS,\n'
                     '                       max_overlap_complex_difference=overlap_difference,\n'
                     '                       job_id=job, attempt=attempt.name,')
    return replace(source, '                physical(cfg)\n',
                   '                physical(cfg)\n                overlap_archive(cfg)\n')


def main():
    sources = {
        "ensemble_inputs.py": inputs((BASE / "ensemble_inputs.py").read_text()),
        "campaign.py": campaign((BASE / "campaign.py").read_text()),
        "build.sh": (BASE / "build.sh").read_text(),
        "submit.sh": (BASE / "submit.sh").read_text().replace("qx_gauss_full", "qx_gauss_dense")
                     .replace("qx_static_gaussian_ensemble", "qx_static_gaussian_dense"),
    }
    if DENSE.exists():
        if all((DENSE / name).is_file() and (DENSE / name).read_text() == body
               for name, body in sources.items()):
            print(f"Verified existing {DENSE}")
            return
        raise SystemExit(f"Existing {DENSE} has different source files")
    with tempfile.TemporaryDirectory(prefix=".qx_dense.", dir=VALIDATION) as tmp:
        stage = Path(tmp) / "dense"
        stage.mkdir()
        for name, body in sources.items():
            (stage / name).write_text(body)
        (stage / ".gitignore").write_text("/build_ensemble/\n/runs/\n/results/\n/slurm_*.out\n/slurm_*.err\n")
        stage.rename(DENSE)
    print(f"Prepared {DENSE}")


if __name__ == "__main__":
    main()
