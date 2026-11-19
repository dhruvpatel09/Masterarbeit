"""Physical geometry, input identities and native sources for the qX 42-to-58 pilot."""
import importlib.util
import itertools
import os
import subprocess
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
NATIVE = HERE.parent / "qx_static_source_time_native"
DESIGN = HERE.parent / "qx_static_source_time"
PREVIOUS = ROOT / "laplace_static/analysis/qx_static_source_time_pilot"
BUILD = HERE / "build"
RUNS = HERE / "runs"
PILOT = (170, 640, 650)
SOURCE = 42
TMAX = 16
TAUS = range(TMAX+1)
TIMES = range(SOURCE, SOURCE+TMAX+1)
AXES = (0, 1, 2, -1)
RADII = (4, 12, 24, 32)
CUTOFFS = (40, 60, 80, 100)
DIRECT_TAUS = (0, 4, 8, 16)
BLOCK_TAUS = (0, 16)
BLOCK_RADII = (4, 24, 32)
SPEC = dict(label="shift42_p10", t0=SOURCE, piter=10, purpose="source_time_shift")
PREFIX = "laplace_static/validation/qx_static_source_time_native/"

# Use the same input fingerprints, projection arithmetic and atomic file writers as the completed pilot.
sys.path.insert(0, str(NATIVE))
from parents import inventory
from receipts import csv_write, digest, read, write
from fixed_projections import quadratic


def expected_keys():
    return set(itertools.product(CUTOFFS, CUTOFFS, TAUS, RADII, AXES))


def direct_keys():
    return set(itertools.product(CUTOFFS, CUTOFFS, DIRECT_TAUS, RADII, (0, 1, 2), (0, 4095)))


def legacy_keys():
    return {key for key in direct_keys() if key[0] == key[1]}


def block_keys():
    return set(itertools.product(CUTOFFS, CUTOFFS, BLOCK_TAUS, BLOCK_RADII, (0, 1, 2)))


def open_previous():
    entry = read(PREVIOUS / "inputs/SOURCES.json")["archive"]
    path = PREVIOUS / "inputs" / entry["filename"]
    if digest(path) != entry["sha256"]:
        raise ValueError("Published source-time archive checksum mismatch")
    return zipfile.ZipFile(str(path))


def pin(name):
    """Use the source design's existing checksum for each fixed control input."""
    path = DESIGN / name
    expected = read(DESIGN / "FILE_MANIFEST.json")["files"][name]["sha256"]
    if digest(path) != expected:
        raise ValueError("Changed control input: " + name)
    return path


def generate(out):
    # Patch isolated copies of the two versioned entry points. The numerical kernels and
    # audit criteria come directly from the build that generated the control data.
    with open_previous() as previous:
        for name in ("scan.c", "check_outputs.py"):
            frozen = previous.read(PREFIX + name)
            if frozen != (NATIVE / name).read_bytes():
                raise ValueError("Published source differs from the archived pilot: " + name)
            (out / name).write_bytes(frozen)
        for name in ("kernels.h", "io_helpers.h", "mpi_helpers.h", "metrics.h"):
            (out / name).write_bytes(previous.read(PREFIX + "build/" + name))
        audit = previous.read(PREFIX + "build/audit_selected.c").decode()
    old = "selected_times[]={" + ",".join(map(str, range(90, 123))) + "}"
    if audit.count(old) != 1:
        raise ValueError("Unexpected parent audit geometry")
    (out / "audit.c").write_text(audit.replace(old, "selected_times[]={" + ",".join(map(str, TIMES)) + "}"))
    subprocess.run(["patch", "--batch", "--fuzz=0", "-s", "-p1", "-i", str(HERE / "short-window.diff")],
                   cwd=str(out), check=True)
    fields = [("matrix_cutoffs", CUTOFFS), ("matrix_radii", RADII), ("matrix_direct_taus", DIRECT_TAUS),
              ("matrix_block_taus", BLOCK_TAUS), ("matrix_block_radii", BLOCK_RADII)]
    lines = ["#define MATRIX_TMAX %d" % TMAX, "#define MATRIX_RECORDS %d" % len(expected_keys()),
             "#define MATRIX_NBLOCK_RADII %d" % len(BLOCK_RADII)]
    for name, values in fields:
        lines.append("static const int %s[]={%s};" % (name, ",".join(map(str, values))))
    lines.append("static int matrix_contains(const int *v,int n,int x) {\n"
                 "    for (int i=0;i<n;i++) if (v[i]==x) return 1;\n    return 0;\n}")
    (out / "matrix_plan.h").write_text("\n".join(lines) + "\n")
    allowed = " || ".join("cfg==%d" % cfg for cfg in PILOT)
    (out / "source_time_plan.h").write_text(
        "static int source_time_scan_allowed(int cfg,int piter,int t0) {\n"
        "    return (%s) && piter==10 && t0==%d;\n}\n" % (allowed, SOURCE))


def validator(directory):
    spec = importlib.util.spec_from_file_location("qx_short_window_checks", str(directory / "check_outputs.py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def physical(cfg):
    records = read(HERE.parent / "qx_static_extension/inputs/RUNS.json")
    record, = [row for row in records if row["configuration"] == cfg]
    if cfg == 640:
        values = Path(record["eigenvalues"])
        vectors = Path(record["eigenvectors"])
        admission = record["eigenvalue_sha256"]
        if digest(values) != admission:
            raise ValueError("Recovered n640 eigenvalue checksum mismatch")
    else:
        root = Path(record["run"])
        admission = digest(root / "COMPLETED.json")
        if admission != record["completion_marker_sha256"]:
            raise ValueError("Saved-mode completion marker changed")
        values, = sorted((root / "eigenvalues").glob("*.h5"))
        vectors = root / "eigenvectors"
    gauge = Path(os.environ.get("QX_ROOT", "/hppfs/scratch/00/di98qes3/qX")) / ("qX_p2n%d" % cfg)
    return dict(configuration=cfg, gauge=inventory.fingerprint(gauge), values=inventory.fingerprint(values),
                eigenvalue_sha256=digest(values), admission_sha256=admission, vector_root=str(vectors),
                vectors=[inventory.fingerprint(vectors/("qX_p2n%d_evec_t%d.h5" % (cfg,t))) for t in TIMES])


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
