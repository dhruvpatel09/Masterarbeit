#!/usr/bin/env python3
"""Run, validate, and collect the qX 42-to-58 position pilot."""
import argparse
import fcntl
import os
import re
import subprocess
import tempfile
from pathlib import Path

from study import (BUILD, HERE, PILOT, RUNS, csv_write, digest, physical, read,
                   validator, write)
from compare import compare, verify_shared_slice


def verified_build():
    subprocess.run(["sha256sum", "--quiet", "-c", "manifest.sha256"], cwd=str(BUILD), check=True)
    return digest(BUILD / "manifest.sha256")


def capture(binary, args, env, target):
    command = ["mpiexec","-n","64",str(BUILD / binary)] + args
    with (target / (binary+".out")).open("x") as out, (target / (binary+".err")).open("x") as err:
        subprocess.run(command, env=env, stdout=out, stderr=err, check=True)


def completed(cfg):
    case = RUNS / ("n%d" % cfg)
    marker = case / "COMPLETE.json"
    if not marker.exists():
        return None
    result = read(marker)
    attempt = result["attempt"]
    if not re.fullmatch(r"job_[0-9]+_[0-2]_[a-zA-Z0-9_-]+",attempt) or result["configuration"] != cfg:
        raise ValueError("Invalid completion identity in " + str(marker))
    out = case / attempt
    for name in ("audit.out","audit.err","scan.out","scan.err","inputs.json"):
        if digest(out / name) != result["files"][name]:
            raise ValueError("Recorded output changed: " + str(out / name))
    return out, result


def run():
    task = int(os.environ["SLURM_ARRAY_TASK_ID"])
    job = os.environ["SLURM_JOB_ID"]
    if (task not in range(len(PILOT)) or not re.fullmatch(r"[0-9]+",job)
            or int(os.environ.get("SLURM_NTASKS",0)) != 64
            or int(os.environ.get("SLURM_JOB_NUM_NODES",0)) != 8):
        raise ValueError("Expected an eight-node, 64-rank pilot array task 0..2")
    cfg = PILOT[task]
    case = RUNS / ("n%d" % cfg)
    case.mkdir(parents=True,exist_ok=True)
    with (case / "active.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        build = verified_build()
        previous = completed(cfg)
        if previous:
            if previous[1]["build_sha256"] != build:
                raise ValueError("A completed result belongs to a different build")
            print("Reusing validated n%d" % cfg)
            return
        out = Path(tempfile.mkdtemp(prefix="job_%s_%d_" % (job,task),dir=str(case)))
        inputs = physical(cfg)
        write(out/"inputs.json",inputs)
        env = dict(os.environ,QX_CFG=str(cfg),QX_T0="42",HYP_PITER="10",EVROOT=inputs["vector_root"],
                   QX_ROOT=str(Path(inputs["gauge"]["path"]).parent))
        checks = validator(BUILD)
        capture("audit",[str(cfg),inputs["gauge"]["path"],inputs["vector_root"],inputs["values"]["path"]],env,out)
        quality = checks.audit(out/"audit.out",cfg)
        capture("scan",[],env,out)
        _, _, summary = checks.scan(out/"scan.out",cfg)
        if physical(cfg) != inputs:
            raise ValueError("Physical input changed during this attempt")
        files = {name:digest(out/name) for name in ("inputs.json","audit.out","audit.err","scan.out","scan.err")}
        result = dict(configuration=cfg,attempt=out.name,build_sha256=build,files=files,
                      audit=quality,scan=summary,array_task=task,job_id=job)
        write(out/"receipt.json",result,exclusive=True)
        os.link(str(out/"receipt.json"),str(case/"COMPLETE.json"))
        print("PASS n%d: %d modes, %d complex matrix rows" % (cfg,quality["modes"],summary["rows"]))


def collect(target):
    cases = []
    for cfg in PILOT:
        record = completed(cfg)
        if record is None:
            raise ValueError("Waiting for validated n%d; no comparison published" % cfg)
        cases.append(record)
    builds = {receipt["build_sha256"] for _,receipt in cases}
    # Replay on another machine needs only the archived inputs and native output logs.
    if len(builds) != 1:
        raise ValueError("The pilot cases used unlike native builds")
    from study import generate
    raw = []
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        generate(directory)
        checks = validator(directory)
        for cfg, (out,receipt) in zip(PILOT,cases):
            if checks.audit(out/"audit.out",cfg) != receipt["audit"]:
                raise ValueError("Audit replay differs from the completed case")
            rows, _, summary = checks.scan(out/"scan.out",cfg)
            if summary != receipt["scan"]:
                raise ValueError("Scan replay differs from the completed case")
            raw.extend(rows)
    shared = verify_shared_slice([(cfg,out) for cfg,(out,_) in zip(PILOT,cases)])
    matrices, projections = compare(raw)
    summary = dict(configurations=list(PILOT),source=42,sinks=[42,58],tau=[0,16],
                   controls=[58,90,122],shared_t58_eigenvalues_checked=shared,matrix_rows=len(raw),paired_matrix_rows=len(matrices),
                   matched_frozen_projections=len(projections),audited_modes=sum(r["audit"]["modes"] for _,r in cases),
                   cases=[r for _,r in cases])
    target = target.resolve()
    target.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=str(target.parent)) as tmp:
        stage = Path(tmp)/"results"
        stage.mkdir()
        csv_write(stage/"matrix_correlators.csv",raw)
        csv_write(stage/"paired_matrix_changes.csv",matrices)
        csv_write(stage/"paired_frozen_projections.csv",projections)
        write(stage/"SUMMARY.json",summary)
        if target.exists():
            for path in stage.iterdir():
                if digest(path) != digest(target/path.name):
                    raise ValueError("Existing results differ. Choose another --output directory.")
        else:
            stage.rename(target)
    print("PASS 3/3 configurations, %d audited modes, %d ordered matrix rows, "
          "%d paired matrices, %d matched frozen projections" %
          (summary["audited_modes"],len(raw),len(matrices),len(projections)))
    print("Shared t/a=58 eigenvalues matched:",shared)
    print("Results:",target)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action")
    sub.add_parser("run")
    sub.add_parser("status")
    c = sub.add_parser("collect")
    c.add_argument("--output",type=Path,default=HERE/"results")
    args = parser.parse_args()
    if args.action == "run":
        run()
    elif args.action == "collect":
        collect(args.output)
    elif args.action == "status":
        for cfg in PILOT:
            print("n%d %s" % (cfg, "validated" if completed(cfg) else "awaiting validated output"))
    else:
        parser.error("choose run, status or collect")


if __name__ == "__main__":
    main()
