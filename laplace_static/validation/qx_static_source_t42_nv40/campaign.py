#!/usr/bin/env python3
"""Run or collect fixed Nv=40 source-position pairs."""
import argparse
import fcntl
import math
import os
import re
import subprocess
import tempfile
from pathlib import Path

from focused_plan import (CALIBRATION, HERE, NATIVE, RADII, RUNS, TASKS, TIMES, WAVES,
                          generate, study)
from paired import baseline, paired_rows, pilot_check

FILES = ("inputs.json", "audit.out", "audit.err", "scan.out", "scan.err")


def completed(cfg):
    case = RUNS / ("n%d" % cfg)
    marker = case / "COMPLETE.json"
    if not marker.exists():
        return None
    rec = study.read(marker)
    task = TASKS.index(cfg)
    if (rec["configuration"] != cfg or rec["array_task"] != task
            or not re.fullmatch(r"[0-9]+", rec["job_id"])
            or not re.fullmatch(r"job_%s_%d_[a-zA-Z0-9_-]+" % (rec["job_id"], task), rec["attempt"])
            or set(rec["files"]) != set(FILES)):
        raise ValueError("Incorrect completion identity for n%d" % cfg)
    out = case / rec["attempt"]
    if study.digest(marker) != study.digest(out / "receipt.json"):
        raise ValueError("Detached completion receipt for n%d" % cfg)
    for name in FILES:
        if study.digest(out / name) != rec["files"][name]:
            raise ValueError("Recorded output changed: " + str(out / name))
    return out, rec


def launch(name, args, env, out):
    with (out / (name+".out")).open("x") as stdout, (out / (name+".err")).open("x") as stderr:
        subprocess.run(["mpiexec","-n","64",str(NATIVE / name)]+args,
                       env=env, stdout=stdout, stderr=stderr, check=True)


def checked_build():
    subprocess.run(["sha256sum","--quiet","-c","manifest.sha256"], cwd=str(NATIVE), check=True)
    return study.digest(NATIVE / "manifest.sha256")


def run():
    task, job = int(os.environ["SLURM_ARRAY_TASK_ID"]), os.environ["SLURM_JOB_ID"]
    if (task not in range(len(TASKS)) or not re.fullmatch(r"[0-9]+",job)
            or int(os.environ.get("SLURM_NTASKS",0)) != 64
            or int(os.environ.get("SLURM_JOB_NUM_NODES",0)) != 8):
        raise ValueError("Expected a planned eight-node, 64-rank array task")
    cfg = TASKS[task]
    case = RUNS / ("n%d" % cfg)
    case.mkdir(parents=True,exist_ok=True)
    with (case / "active.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        build = checked_build()
        existing = completed(cfg)
        if existing:
            if existing[1]["build_sha256"] != build:
                raise ValueError("Existing result belongs to a different build")
            print("Reusing validated n%d" % cfg)
            return
        out = Path(tempfile.mkdtemp(prefix="job_%s_%d_" % (job, task),dir=str(case)))
        inputs = study.physical(cfg)
        study.write(out / "inputs.json", inputs)
        env = dict(os.environ, QX_CFG=str(cfg), QX_T0="42", HYP_PITER="10",
                   EVROOT=inputs["vector_root"], QX_ROOT=str(Path(inputs["gauge"]["path"]).parent))
        checks = study.validator(NATIVE)
        launch("audit",[str(cfg),inputs["gauge"]["path"],inputs["vector_root"],inputs["values"]["path"]],env,out)
        audit = checks.audit(out / "audit.out", cfg)
        launch("scan",[],env,out)
        values, _, scan = checks.scan(out / "scan.out", cfg)
        control = pilot_check(values) if cfg == CALIBRATION else None
        if study.physical(cfg) != inputs:
            raise ValueError("Physical inputs changed during the measurement")
        rec = dict(configuration=cfg,array_task=task,job_id=job,array_job_id=os.environ.get("SLURM_ARRAY_JOB_ID"),
                   attempt=out.name,build_sha256=build,audit=audit,scan=scan,calibration=control,
                   files={name:study.digest(out / name) for name in FILES})
        study.write(out / "receipt.json",rec,exclusive=True)
        os.link(str(out / "receipt.json"), str(case / "COMPLETE.json"))
        print("PASS n%d, %d audited modes, %d complex rows%s" %
              (cfg,audit["modes"],scan["rows"],", archived n170 diagonals reproduced" if control else ""))


def collect(wave, target):
    cohort = WAVES[wave]
    records = []
    for cfg in (CALIBRATION,) + cohort:
        result = completed(cfg)
        if not result:
            raise ValueError("Awaiting array index %d (n%d)" % (TASKS.index(cfg),cfg))
        records.append(result)
    if len({rec["build_sha256"] for _,rec in records}) != 1:
        raise ValueError("Cases used different builds")
    central, reference = baseline(cohort)
    pairs = []
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        generate(directory)
        checks = study.validator(directory)
        for out, rec in records:
            cfg = rec["configuration"]
            if checks.audit(out / "audit.out",cfg) != rec["audit"]:
                raise ValueError("Saved-mode replay differs for n%d" % cfg)
            values, _, scan = checks.scan(out / "scan.out",cfg)
            if scan != rec["scan"]:
                raise ValueError("Scan replay differs for n%d" % cfg)
            if cfg == CALIBRATION:
                if pilot_check(values) != rec["calibration"]:
                    raise ValueError("Archived pilot replay differs")
            else:
                pairs.extend(paired_rows(cfg,values,central[cfg]))
    endpoints = [row for row in pairs if row["tau_over_a"] == 16]
    descriptive = {}
    for r in RADII:
        rows = [row for row in endpoints if row["R_over_a"] == r]
        differences = [row["delta_Re_over_Re90_0"] for row in rows]
        descriptive["r%d" % r] = dict(pairs=len(rows),negative=sum(v<0 for v in differences),
                                       mean_delta_over_Re90_0=math.fsum(differences)/len(rows))
    summary = dict(cohort=wave,configurations=list(cohort),calibration=records[0][1]["calibration"],
                   discovery_configurations=list(study.PILOT),unverified_at_preflight=[100],
                   t0=42,reference_t0=90,temporal_separations=[0,16],radii=list(RADII),Nv=40,piter=10,
                   primary=dict(R_over_a=12,tau_over_a=16,quantity="delta_Re_over_Re90_0"),control_R_over_a=4,
                   endpoint_tau16=descriptive,central_reference={k:reference[k] for k in ("path","sha256")},
                   matched_rows=len(pairs),
                   cases=[rec for _,rec in records])
    target = Path(target)
    target.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=str(target.parent)) as tmp:
        stage = Path(tmp) / "result"
        stage.mkdir()
        study.csv_write(stage / "paired_correlators.csv",pairs)
        study.csv_write(stage / "endpoints_tau16.csv",endpoints)
        study.write(stage / "SUMMARY.json",summary)
        with (RUNS / "collect.lock").open("a") as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            if target.exists():
                if ({p.name for p in stage.iterdir()} != {p.name for p in target.iterdir()}
                        or any(study.digest(p) != study.digest(target / p.name) for p in stage.iterdir())):
                    raise ValueError("Existing report differs: " + str(target))
            else:
                stage.rename(target)
    print("PASS n170 calibration and %d new configurations, %d matched axis-averaged rows." %
          (len(cohort),len(pairs)))
    for r in (12,4):
        d = descriptive["r%d" % r]
        print("r/a=%d, tau/a=16: mean (Re C42 - Re C90) / Re C90(0) = %+.6g; negative on %d/%d." %
              (r,d["mean_delta_over_Re90_0"],d["negative"],d["pairs"]))
    print("Results:", target)


def n100():
    records = study.read(HERE.parent / "qx_static_extension/inputs/RUNS.json")
    rec, = [r for r in records if r["configuration"] == 100]
    registered = Path(rec["run"])
    marker = registered / "COMPLETED.json"
    vector_view = registered / "eigenvectors"
    print("Registered eigenvector view:",vector_view)
    if vector_view.is_symlink():
        print("Symlink target:",os.readlink(str(vector_view)))
    locations = [("registered",vector_view)]
    if marker.is_file() and study.digest(marker) == rec["completion_marker_sha256"]:
        locations.append(("recorded source", Path(study.read(marker)["source_run"]) / "eigenvectors"))
    else:
        print("Registered completion marker unavailable or changed.")
    for label, root in locations:
        missing, empty, unreadable = [], [], []
        for t in TIMES:
            path = root / ("qX_p2n100_evec_t%d.h5" % t)
            try:
                if not path.is_file():
                    missing.append(t)
                elif path.stat().st_size == 0:
                    empty.append(t)
                elif not os.access(str(path),os.R_OK):
                    unreadable.append(t)
            except OSError:
                unreadable.append(t)
        print("%s %s | nonempty/readable %d/17 | missing %s | empty %s | unreadable %s" %
              (label,root,17-len(missing)-len(empty)-len(unreadable),missing,empty,unreadable))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action")
    sub.add_parser("run")
    sub.add_parser("n100")
    for action in ("status","collect"):
        cmd = sub.add_parser(action)
        cmd.add_argument("wave",choices=sorted(WAVES))
    args = parser.parse_args()
    if args.action == "run":
        run()
    elif args.action == "n100":
        n100()
    elif args.action == "status":
        for cfg in (CALIBRATION,) + WAVES[args.wave]:
            print("index %2d  n%d  %s" % (TASKS.index(cfg),cfg,"validated" if completed(cfg) else "awaiting result"))
    elif args.action == "collect":
        collect(args.wave,HERE / "results" / args.wave)
    else:
        parser.error("choose run, status, collect or n100")


if __name__ == "__main__":
    main()
