#!/usr/bin/env python3
"""Preflight, measure and validate full qX Gaussian matrices."""
import argparse
import csv
import fcntl
import importlib.util
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile
import time

from ensemble_inputs import (AXES, CALIBRATION, CONFIGS, CONTROL_RADII, CUTS, FLAT_SHA256, HERE, MU, PILOT, PROFILES,
                             RADII, T0, TAUS, WIDTHS, flat_archive, legacy, physical, pilot_inputs, study)

BUILD = HERE / "build_ensemble"
RUNS = HERE / "runs"
RESULTS = HERE / "results"
PILOT_RADII = tuple(pilot_inputs.RADII)
FLAT_ROWS = len(TAUS) * len(RADII) * len(AXES)
GAUSSIAN_ROWS = FLAT_ROWS * len(PROFILES)**2
FLAT_REFERENCE_ROWS = len(TAUS)*len(CONTROL_RADII)*len(AXES)
OVERLAP_ROWS = FLAT_REFERENCE_ROWS*(len(PROFILES)**2+1)


def row_key(row):
    return tuple(int(row[k]) for k in ("tau", "R", "axis", "Nv")) + (row["src"], row["sink"])


def calibration_rows():
    base = PILOT / "results"
    summary = study.read(base / "SUMMARY.json")
    path = base / "correlators.csv"
    if summary["configuration"] != CALIBRATION or summary["csv_sha256"] != study.digest(path):
        raise ValueError("Original n650 Gaussian result differs from its receipt")
    legacy_rows = {}
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            if (int(row["cfg"]) != CALIBRATION or int(row["t0"]) != T0
                    or int(row["t1"]) != T0+int(row["tau"])):
                raise ValueError("Wrong geometry in the original n650 Gaussian result")
            if int(row["Nv"]) == 100:
                key = row_key(row)
                if key in legacy_rows:
                    raise ValueError("Duplicate original n650 Gaussian row")
                legacy_rows[key] = complex(float(row["re"]), float(row["im"]))
    if len(legacy_rows) != len(TAUS)*len(PILOT_RADII)*len(AXES)*(len(PROFILES)**2+1):
        raise ValueError("Incomplete original n650 Gaussian control")
    return legacy_rows


def compare_calibration(rows):
    old = calibration_rows()
    count = 0
    for row in rows:
        key = row_key(row)
        if key[1] not in PILOT_RADII:
            continue
        ref = old.pop(key)
        legacy.near(float(row["re"]), ref.real)
        legacy.near(float(row["im"]), ref.imag)
        count += 1
    if old:
        raise ValueError("Missing n650 Gaussian calibration rows")
    return count


def overlap_archive(cfg):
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


def checked(cfg):
    folder = RESULTS / ("n%d" % cfg)
    if not folder.exists():
        return None
    rec = study.read(folder / "SUMMARY.json")
    expected = dict(configuration=cfg, t0=T0, tau=list(TAUS), radii=list(RADII), retained=list(CUTS),
                    mu=MU, widths=list(WIDTHS), piter=10, flat_archive_sha256=FLAT_SHA256)
    if (any(rec.get(k) != v for k, v in expected.items())
            or rec["checks"]["gaussian_rows"] != GAUSSIAN_ROWS or rec["checks"]["flat_controls"] != FLAT_ROWS
            or rec["checks"]["flat_reference_rows"] != FLAT_REFERENCE_ROWS
            or rec["overlap_control_rows"] != OVERLAP_ROWS
            or rec["audit"]["modes"] != 3300 or rec["csv_sha256"] != study.digest(folder/"correlators.csv")):
        raise ValueError("Invalid ensemble result or checksum on n%d" % cfg)
    if cfg == CALIBRATION and rec["pilot_control_rows"] != len(TAUS)*len(PILOT_RADII)*len(AXES)*17:
        raise ValueError("Missing n650 Gaussian replay")
    return rec


def checked_build():
    subprocess.run(["sha256sum", "--quiet", "-c", "manifest.sha256"], cwd=str(BUILD), check=True)
    return study.digest(BUILD/"manifest.sha256")


def launch(name, args, env, attempt):
    with (attempt/(name+".out")).open("x") as out, (attempt/(name+".err")).open("x") as err:
        subprocess.run(["mpiexec", "-n", "64", str(BUILD/name)] + args,
                       env=env, stdout=out, stderr=err, check=True)


def audit_to_table(path, table, cfg):
    check = legacy.audit(path, cfg)
    values = pilot_inputs.eigenvalues(path.read_text(), cfg)
    if cfg == CALIBRATION and values != pilot_inputs.eigenvalues(pilot_inputs.central_text(cfg,"audit.out"), cfg):
        raise ValueError("Fresh n650 spectrum differs from the pilot")
    with table.open("x") as out:
        for (t, i), value in sorted(values.items()):
            out.write("%d %d %d %.17g\n" % (cfg,t,i,value))
    return check


def run():
    index, job = int(os.environ["SLURM_ARRAY_TASK_ID"]), os.environ["SLURM_JOB_ID"]
    if (index not in range(len(CONFIGS)) or not re.fullmatch(r"[0-9]+",job)
            or os.environ.get("SLURM_NTASKS") != "64" or os.environ.get("SLURM_JOB_NUM_NODES") != "8"):
        raise ValueError("Expected a planned eight-node, 64-rank array task")
    cfg = CONFIGS[index]
    lock_dir = RUNS / ("n%d" % cfg)
    lock_dir.mkdir(parents=True, exist_ok=True)
    with (lock_dir/"active.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        build = checked_build()
        previous = checked(cfg)
        if previous:
            if previous["build_sha256"] != build:
                raise ValueError("Existing result belongs to a different scanner build")
            print("Reused validated n%d" % cfg, flush=True)
            return
        started = time.monotonic()
        flat_archive()
        if cfg == CALIBRATION:
            calibration_rows()
        inputs = physical(cfg)
        overlap_archive(cfg)
        attempt = Path(tempfile.mkdtemp(prefix="job_"+job+"_", dir=str(lock_dir)))
        study.write(attempt/"inputs.json", inputs)
        gauge = inputs["gauge"]["path"]
        env = dict(os.environ, QX_CFG=str(cfg), HYP_PITER="10", EVROOT=inputs["vector_root"],
                   QX_ROOT=str(Path(gauge).parent))
        print("Auditing n%d on the 33 central slices" % cfg, flush=True)
        launch("audit", [str(cfg), gauge, env["EVROOT"], inputs["values"]["path"]], env, attempt)
        audit = audit_to_table(attempt/"audit.out", attempt/"eigenvalues.txt", cfg)
        print("Measuring all ordered Gaussian pairs at 32 radii", flush=True)
        launch("scan", [str(attempt/"eigenvalues.txt")], env, attempt)

        spec = importlib.util.spec_from_file_location("qx_ensemble_scan_checks", str(BUILD/"checks.py"))
        checks = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(checks)
        rows, scan = checks.validate(attempt/"scan.out",cfg)
        overlap_difference = compare_overlap(cfg, rows)
        pilot_rows = compare_calibration(rows) if cfg == CALIBRATION else None
        if physical(cfg) != inputs:
            raise ValueError("Physical inputs changed during the measurement")
        RESULTS.mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(prefix=".result.", dir=str(RESULTS)) as tmp:
            stage = Path(tmp)/"result"
            stage.mkdir()
            study.csv_write(stage/"correlators.csv",rows)
            rec = dict(configuration=cfg, t0=T0, tau=list(TAUS), radii=list(RADII), retained=list(CUTS),
                       mu=MU, widths=list(WIDTHS), piter=10, audit=audit, checks=scan, pilot_control_rows=pilot_rows,
                       overlap_control_rows=OVERLAP_ROWS,
                       max_overlap_complex_difference=overlap_difference,
                       job_id=job, attempt=attempt.name, elapsed_seconds=time.monotonic()-started,
                       build_sha256=build, flat_archive_sha256=FLAT_SHA256, eigenvalue_sha256=inputs["eigenvalue_sha256"],
                       source_and_log_sha256={p.name:study.digest(p) for p in attempt.iterdir() if p.is_file()},
                       csv_sha256=study.digest(stage/"correlators.csv"))
            study.write(stage/"SUMMARY.json", rec)
            stage.rename(RESULTS/("n%d" % cfg))
        print("PASS n%d: %d ordered Gaussian rows, %d flat controls, %.0f seconds"
              % (cfg,GAUSSIAN_ROWS, FLAT_ROWS,rec["elapsed_seconds"]),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action")
    sub.add_parser("run")
    for name in ("preflight", "status"):
        cmd = sub.add_parser(name)
        cmd.add_argument("configs", type=int, nargs="*", metavar="CONFIG")
    args = parser.parse_args()
    if args.action in ("preflight", "status"):
        invalid = [cfg for cfg in args.configs if cfg not in CONFIGS]
        if invalid:
            parser.error("expected configuration IDs 100 through 800 in steps of 10: " +
                         ", ".join(map(str, invalid)))
    if args.action == "run":
        run()
    elif args.action == "preflight":
        selected = args.configs or CONFIGS
        flat_archive()
        if CALIBRATION in selected:
            calibration_rows()
        failures = []
        for cfg in selected:
            try:
                physical(cfg)
                overlap_archive(cfg)
            except (OSError, ValueError) as e:
                failures.append(cfg)
                print("BLOCKED n%d: %s" % (cfg,e))
            else:
                print("READY n%d (array index %d)" % (cfg,CONFIGS.index(cfg)))
        print("Ready: %d/%d" % (len(selected)-len(failures),len(selected)))
        if failures:
            raise SystemExit(1)
    elif args.action == "status":
        for cfg in args.configs or CONFIGS:
            rec = checked(cfg)
            note = "waiting" if rec is None else "PASS, %.0f s, job %s" % (rec["elapsed_seconds"],rec["job_id"])
            print("index %d n%d %s" % (CONFIGS.index(cfg),cfg,note))
    else:
        parser.error("choose preflight, status, or run")


if __name__ == "__main__":
    main()
