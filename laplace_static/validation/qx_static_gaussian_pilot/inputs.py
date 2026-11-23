"""Reuse the central n650 source-time audit, hard diagonals and MPI implementation."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
previous_path = sys.path[:]
try:
    sys.path.insert(0, str(HERE.parent / "qx_static_source_t42"))
    import study
    from parents import legacy
finally:
    sys.path[:] = previous_path

CFG = 650
T0 = 90
TAUS = range(33)
RADII = (4, 12, 24, 32)
AXES = (0, 1, 2, -1)
CUTS = (40, 100)
PROFILES = ("g004", "g007", "g010", "g040")
WIDTHS = (.004, .007, .010, .040)
MU = .010
CASE = study.PREFIX + "campaigns/pilot/case_002/attempt_0001/"
REFERENCE = CASE + "reference90_p10.out"


def generate(directory):
    matrix = HERE.parent / "qx_static_matrix/scan.c"
    if study.digest(matrix) != "c3aa5062676da54c27987de6726843545f31c555e186fcf62205390093d2cbc5":
        raise ValueError("Central matrix scanner changed")
    shutil.copyfile(str(matrix), str(directory / "scan.c"))
    with study.open_previous() as archive:
        for name in ("kernels.h", "io_helpers.h", "mpi_helpers.h", "metrics.h", "matrix_plan.h"):
            data = archive.read(study.PREFIX + "build/" + name)
            if name == "matrix_plan.h":
                data = b"#define MATRIX_T0 90\n" + data
            (directory / name).write_bytes(data)
        (directory / "audit.c").write_bytes(archive.read(study.PREFIX + "build/audit_selected.c"))
    subprocess.run(["patch", "--batch", "--fuzz=0", "-s", "-p1", "-i", str(HERE / "gaussian-scan.diff")],
                   cwd=str(directory), check=True)


def physical():
    with study.open_previous() as archive:
        case = json.loads(archive.read(CASE + "CASE.json").decode())
    if case["configuration"] != CFG or case["input"]["configuration"] != CFG:
        raise ValueError("Wrong archived case")
    recorded = case["input"]
    gauge = Path(os.environ.get("QX_ROOT", Path(recorded["gauge"]["path"]).parent)) / ("qX_p2n%d" % CFG)
    eig = Path(recorded["eigenvalues"]["path"])
    if study.digest(eig) != recorded["eigenvalues"]["sha256"]:
        raise ValueError("n650 eigenvalue file differs from the published audit")
    vectors = {v["time"]: Path(v["path"]) for v in recorded["vectors"]}
    vecdir = vectors[T0].parent
    files = []
    for tau in TAUS:
        t = T0+tau
        if vectors[t] != vecdir / ("qX_p2n%d_evec_t%d.h5" % (CFG,t)):
            raise ValueError("Inconsistent saved eigenvector inventory")
        files.append(study.inventory.fingerprint(vectors[t]))
    return dict(configuration=CFG, gauge=study.inventory.fingerprint(gauge),
                eigenvalues=study.inventory.fingerprint(eig), eigenvalue_sha256=recorded["eigenvalues"]["sha256"],
                vector_root=str(vecdir), vectors=files)


def eigenvalues(text):
    values = {}
    for row in legacy.rows(text, "MODE"):
        t, i = int(row["t"]), int(row["i"])
        if t-T0 not in TAUS:
            continue
        if int(row["cfg"]) != CFG or (t,i) in values:
            raise ValueError("Incorrect or duplicate mode in n650 weight table")
        values[t,i] = float(row["lambda"])
    if set(values) != {(T0+tau,i) for tau in TAUS for i in range(100)}:
        raise ValueError("Incomplete n650 weight table")
    return values


def archived_values(archive):
    return eigenvalues(archive.read(CASE + "audit97.out").decode())


def write_table(audit, table):
    summary = legacy.audit(audit, CFG)
    values = eigenvalues(audit.read_text())
    with study.open_previous() as archive:
        if values != archived_values(archive):
            raise ValueError("Fresh n650 spectrum differs from the published central audit")
    with table.open("x") as stream:
        for (t,i), value in sorted(values.items()):
            stream.write("%d %d %d %.17g\n" % (CFG,t,i,value))
    return summary


def flat_references():
    with study.open_previous() as archive:
        text = archive.read(REFERENCE).decode()
    refs = {}
    for row in legacy.rows(text, "MATRIX_RT"):
        cut = int(row["Nv_src"])
        if cut not in CUTS or row["Nv_src"] != row["Nv_sink"]:
            continue
        tau,r,axis = (int(row[k]) for k in ("tau","R","axis"))
        key = (tau,r,axis,cut)
        if (int(row["cfg"]) != CFG or int(row["t0"]) != T0 or int(row["t1"]) != T0+tau
                or row["piter"] != "10" or row["scheme"] != "fixed" or key in refs
                or int(row["Nsrc"]) != 64**3 * (3 if axis == -1 else 1)):
            raise ValueError("Incorrect archived n650 flat control")
        refs[key] = complex(float(row["L_RE"]), float(row["L_IM"]))
    if set(refs) != {(t,r,a,c) for t in TAUS for r in RADII for a in AXES for c in CUTS}:
        raise ValueError("Incomplete archived flat controls")
    return refs


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
