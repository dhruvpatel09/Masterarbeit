"""Geometry and admitted inputs for the central qX Gaussian ensemble."""
import csv
from functools import lru_cache
from itertools import product
import math
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent / "qx_static_gaussian_pilot"
EXTENSION = HERE.parent / "qx_static_extension"
sys.path.insert(0, str(PILOT))
try:
    import inputs as pilot_inputs
finally:
    sys.path.remove(str(PILOT))

study = pilot_inputs.study
legacy = pilot_inputs.legacy
AXES, PROFILES = pilot_inputs.AXES, pilot_inputs.PROFILES
T0, TAUS, MU, WIDTHS = pilot_inputs.T0, pilot_inputs.TAUS, pilot_inputs.MU, pilot_inputs.WIDTHS
CONFIGS = tuple(range(100, 801, 10))
CONTROL_RADII = (1, 2, 4, 8, 12, 16, 20, 23, 24, 25, 28, 32)
RADII = tuple(range(1, 33))
CUTS = (100,)
CALIBRATION = 650
FLAT_ARCHIVE = (HERE.parents[1] / "analysis/qx_static_extension_71configs/inputs/job5958012"
                / "campaigns/late_modes_full71/correlators.csv")
FLAT_SHA256 = "803a7367381a4b1b3bf715cf89f7413b1c478f9f47d07b6d8f5a29094ec754f3"


def physical(cfg):
    records = study.read(EXTENSION / "inputs/RUNS.json")
    rec, = [row for row in records if row["configuration"] == cfg]
    if cfg == 640:
        values = Path(rec["eigenvalues"])
        vector_root = Path(rec["eigenvectors"])
        admission = rec["eigenvalue_sha256"]
        if study.digest(values) != admission:
            raise ValueError("Recovered n640 eigenvalue checksum mismatch")
    else:
        run = Path(rec["run"])
        admission = study.digest(run / "COMPLETED.json")
        if admission != rec["completion_marker_sha256"]:
            raise ValueError("Saved-mode completion marker changed for n%d" % cfg)
        values, = sorted((run / "eigenvalues").glob("*.h5"))
        vector_root = run / "eigenvectors"
    gauge = Path(os.environ.get("QX_ROOT", "/hppfs/scratch/00/di98qes3/qX")) / ("qX_p2n%d" % cfg)
    vectors = [vector_root / ("qX_p2n%d_evec_t%d.h5" % (cfg, T0 + t)) for t in TAUS]
    paths = [gauge, values] + vectors
    for path in paths:
        if not os.access(str(path), os.R_OK):
            raise ValueError("Unreadable or missing input: " + str(path))
    stamps = [study.inventory.fingerprint(path) for path in paths]
    return dict(configuration=cfg, gauge=stamps[0], values=stamps[1],
                vector_root=str(vector_root), vectors=stamps[2:],
                eigenvalue_sha256=study.digest(values), admission_sha256=admission)


@lru_cache(maxsize=1)
def flat_archive():
    if study.digest(FLAT_ARCHIVE) != FLAT_SHA256:
        raise ValueError("Archived full-cohort flat controls differ from the pinned input")
    references = {}
    with FLAT_ARCHIVE.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if (row["piter"], row["scheme"], row["Nv"]) != ("10", "fixed", "100"):
                continue
            cfg, t, r, axis = (int(row[x]) for x in ("cfg", "tau", "R", "axis"))
            key = cfg, t, r, axis
            z = complex(float(row["L_RE"]), float(row["L_IM"]))
            if (key in references or row["t0"] != str(T0)
                    or int(row["Nsrc"]) != 64**3 * (3 if axis == -1 else 1)
                    or not (math.isfinite(z.real) and math.isfinite(z.imag))):
                raise ValueError("Invalid archived flat-control row")
            references[key] = z
    if set(references) != set(product(CONFIGS, TAUS, CONTROL_RADII, AXES)):
        raise ValueError("Incomplete full-cohort flat controls")
    return references


def flat_references(cfg):
    refs = flat_archive()
    return {(t,r,a,100): refs[cfg,t,r,a] for t,r,a in product(TAUS,CONTROL_RADII,AXES)}


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise ValueError("Gaussian pilot source differs at: " + old)
    return text.replace(old, new)


def generate(dest):
    # Reuse the pilot contraction and audit. Generate isolated variants so that
    # its build and saved results continue to be usable.
    pilot_inputs.generate(dest)
    variants = {
        "matrix_plan.h": (dest / "matrix_plan.h", [
            ("matrix_radii[]={4,12,24,32}", "matrix_radii[]={%s}" % ",".join(map(str, RADII))),
        ]),
        "scan.c": (dest / "scan.c", [
            ("matrix_contains(matrix_radii,4,r)", "matrix_contains(matrix_radii,sizeof(matrix_radii)/sizeof(matrix_radii[0]),r)"),
            ("for(int i=0;i<4;i++)\n        emit_profiles", "for(size_t i=0;i<sizeof(matrix_radii)/sizeof(matrix_radii[0]);i++)\n        emit_profiles"),
            ('fail(argc!=2 || (cfg!=170 && cfg!=640 && cfg!=650) || piter!=10, "expected central pilot configuration, piter 10 and one eigenvalue table");',
             'fail(argc!=2 || piter!=10, "expected piter 10 and one eigenvalue table");'),
            ("cutoffs=40,100", "cutoffs=100"),
            ("radii=4,12,24,32", "radii=" + ",".join(map(str, RADII))),
        ]),
        "measurement.h": (PILOT / "measurement.h", [
            ("(MATRIX_TMAX+1)*4*4*truncations*pairs",
             "(MATRIX_TMAX+1)*(sizeof(matrix_radii)/sizeof(matrix_radii[0]))*4*truncations*pairs"),
        ]),
        "gaussian.h": (PILOT / "gaussian.h", [
            ("truncations = 2,", "truncations = 1,"),
            ("pairs = widths * widths + 1, low_modes = 40", "pairs = widths * widths + 1"),
            ("{low_modes, NV}", "{NV}"),
            ("if (n+1 != low_modes && n+1 != NV) continue;\n        int cut = n+1 == low_modes ? 0 : 1;",
             "if (n+1 != NV) continue;\n        int cut = 0;"),
            ("add_weighted(&out[1][p], product, w);\n            if (i<low_modes && j<low_modes) add_weighted(&out[0][p], product, w);",
             "add_weighted(&out[0][p], product, w);"),
        ]),
        "checks.py": (PILOT / "checks.py", [
            ("from inputs import AXES, CFG, CUTS, PROFILES, RADII, T0, TAUS, flat_references, legacy",
             "from ensemble_inputs import AXES, CALIBRATION as CFG, CUTS, PROFILES, RADII, T0, TAUS, flat_references, legacy"),
            ('cutoffs="40,100"', 'cutoffs="100"'),
            ('radii="4,12,24,32"', 'radii=",".join(map(str, RADII))'),
        ]),
    }
    for name, (original, edits) in variants.items():
        text = original.read_text()
        for old, new in edits:
            text = replace_once(text, old, new)
        if name == "checks.py":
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
        (dest / name).write_text(text)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
