"""Inputs, audited spectra and flat controls for the three central qX configurations."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import zipfile

HERE = Path(__file__).resolve().parent
previous_path = sys.path[:]
try:
    sys.path.insert(0, str(HERE.parent / "qx_static_source_t42"))
    import study
    from parents import legacy
finally:
    sys.path[:] = previous_path

CFG = 650
CONFIGURATIONS = (170, 640, 650)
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
MATRIX_PILOT = HERE.parents[1] / "analysis/qx_static_matrix_pilot"


def central_text(cfg, filename):
    """Read the original source-90 matrix pilot for this configuration."""
    index = CONFIGURATIONS.index(cfg)
    source = study.read(MATRIX_PILOT / "inputs/SOURCES.json")["review_archive"]
    path = MATRIX_PILOT / source["path"]
    if study.digest(path) != source["sha256"]:
        raise ValueError("Original central matrix archive checksum mismatch")
    prefix = "laplace_static/validation/qx_static_matrix/campaigns/pilot/case_%03d/attempt_0001/" % index
    with zipfile.ZipFile(str(path)) as archive:
        return archive.read(prefix + filename).decode()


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


def physical(cfg=CFG):
    case = json.loads(central_text(cfg, "CASE.json"))
    if case["configuration"] != cfg or case["input"]["configuration"] != cfg:
        raise ValueError("Wrong archived case")
    recorded = case["input"]
    gauge = Path(os.environ.get("QX_ROOT", Path(recorded["gauge"]["path"]).parent)) / ("qX_p2n%d" % cfg)
    eig = Path(recorded["eigenvalues"])
    if study.digest(eig) != recorded["eigenvalue_sha256"]:
        raise ValueError("n%d eigenvalue file differs from its published audit" % cfg)
    vecdir = Path(recorded["eigenvectors"])
    vectors = [vecdir / ("qX_p2n%d_evec_t%d.h5" % (cfg, T0+tau)) for tau in TAUS]
    if vectors != [Path(v["path"]) for v in recorded["vectors"]]:
        raise ValueError("Inconsistent saved eigenvector inventory")
    gauge_info = study.inventory.fingerprint(gauge)
    vector_info = [study.inventory.fingerprint(v) for v in vectors]
    for info, original in zip([gauge_info] + vector_info, [recorded["gauge"]] + recorded["vectors"]):
        if info["bytes"] != original["size"] or not os.access(info["path"], os.R_OK):
            raise ValueError("Unreadable input or unexpected byte count: " + info["path"])
    return dict(configuration=cfg, gauge=gauge_info,
                eigenvalues=study.inventory.fingerprint(eig), eigenvalue_sha256=recorded["eigenvalue_sha256"],
                vector_root=str(vecdir), vectors=vector_info)


def eigenvalues(text, cfg=CFG):
    values = {}
    for row in legacy.rows(text, "MODE"):
        t, i = int(row["t"]), int(row["i"])
        if t-T0 not in TAUS:
            continue
        if int(row["cfg"]) != cfg or (t,i) in values:
            raise ValueError("Incorrect or duplicate mode in n%d weight table" % cfg)
        values[t,i] = float(row["lambda"])
    if set(values) != {(T0+tau,i) for tau in TAUS for i in range(100)}:
        raise ValueError("Incomplete n%d weight table" % cfg)
    return values


def archived_values(archive):
    return eigenvalues(archive.read(CASE + "audit97.out").decode())


def write_table(audit, table, cfg=CFG):
    summary = legacy.audit(audit, cfg)
    values = eigenvalues(audit.read_text(), cfg)
    if values != eigenvalues(central_text(cfg, "audit.out"), cfg):
        raise ValueError("Fresh n%d spectrum differs from its published central audit" % cfg)
    with table.open("x") as stream:
        for (t,i), value in sorted(values.items()):
            stream.write("%d %d %d %.17g\n" % (cfg,t,i,value))
    return summary


def flat_references(cfg=CFG):
    text = central_text(cfg, "p10.out")
    refs = {}
    for row in legacy.rows(text, "MATRIX_RT"):
        cut = int(row["Nv_src"])
        if cut not in CUTS or row["Nv_src"] != row["Nv_sink"]:
            continue
        tau,r,axis = (int(row[k]) for k in ("tau","R","axis"))
        key = (tau,r,axis,cut)
        if (int(row["cfg"]) != cfg or int(row["t0"]) != T0
                or row["piter"] != "10" or row["scheme"] != "fixed" or key in refs
                or int(row["Nsrc"]) != 64**3 * (3 if axis == -1 else 1)):
            raise ValueError("Incorrect archived n%d flat control" % cfg)
        refs[key] = complex(float(row["L_RE"]), float(row["L_IM"]))
    if set(refs) != {(t,r,a,c) for t in TAUS for r in RADII for a in AXES for c in CUTS}:
        raise ValueError("Incomplete archived flat controls")
    return refs


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
