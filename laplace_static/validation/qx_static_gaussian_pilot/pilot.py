#!/usr/bin/env python3
"""Measure and report the central qX Gaussian pilot on n650."""
import argparse
import csv
import fcntl
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile

from checks import validate
from inputs import (AXES, CFG, CUTS, HERE, MU, PROFILES, RADII, T0, TAUS, WIDTHS, archived_values,
                    physical, study, write_table)

BUILD = HERE / "build"
RUNS = HERE / "runs"
RESULTS = HERE / "results"


def spectrum():
    with study.open_previous() as archive:
        values = archived_values(archive)
    print("n650 t/a=96. Fraction of the squared endpoint-weight norm in modes 1 through 40.")
    for sigma in WIDTHS:
        w2 = [math.exp(-((values[96,i]-MU)/sigma)**2) for i in range(100)]
        print("sigma %.3f  %.6f%%" % (sigma,100*math.fsum(w2[:40])/math.fsum(w2)))


def checked_results():
    summary = study.read(RESULTS / "SUMMARY.json")
    if study.digest(RESULTS / "correlators.csv") != summary["csv_sha256"]:
        raise ValueError("Committed CSV differs from the collected Gaussian result")
    return summary


def launch(name, arguments, env, case):
    with (case/(name+".out")).open("x") as out, (case/(name+".err")).open("x") as err:
        subprocess.run(["mpiexec","-n","64",str(BUILD/name)]+arguments, env=env,
                       stdout=out, stderr=err, check=True)


def run():
    job = os.environ.get("SLURM_JOB_ID", "")
    if (not re.fullmatch("[0-9]+",job) or os.environ.get("SLURM_NTASKS")!="64"
            or os.environ.get("SLURM_JOB_NUM_NODES")!="8"):
        raise ValueError("Run in the planned eight-node, 64-rank allocation")
    RUNS.mkdir(exist_ok=True)
    with (RUNS/"active.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        subprocess.run(["sha256sum","--quiet","-c","manifest.sha256"],cwd=str(BUILD),check=True)
        build = study.digest(BUILD/"manifest.sha256")
        if RESULTS.exists():
            if checked_results()["build_sha256"] != build:
                raise ValueError("Existing Gaussian result belongs to a different build")
            print("Reused validated Gaussian result for n650.")
            return
        case = Path(tempfile.mkdtemp(prefix="job_"+job+"_",dir=str(RUNS)))
        inputs = physical()
        study.write(case/"inputs.json",inputs)
        gauge = inputs["gauge"]["path"]
        env = dict(os.environ,QX_CFG=str(CFG),HYP_PITER="10",EVROOT=inputs["vector_root"],
                   QX_ROOT=str(Path(gauge).parent))
        print("Auditing 33 slices on n650",flush=True)
        launch("audit",[str(CFG),gauge,env["EVROOT"],inputs["eigenvalues"]["path"]],env,case)
        table = case/"eigenvalues.txt"
        audit = write_table(case/"audit.out",table)
        print("Measuring four Gaussian profiles at both cutoffs",flush=True)
        launch("scan",[str(table)],env,case)
        rows, checks = validate(case/"scan.out")
        if inputs != physical():
            raise ValueError("Inputs changed during this pilot")
        files = {p.name: study.digest(p) for p in case.iterdir() if p.is_file()}
        with tempfile.TemporaryDirectory(prefix=".results.",dir=str(HERE)) as tmp:
            stage = Path(tmp)/"results"
            stage.mkdir()
            csv_path = stage/"correlators.csv"
            study.csv_write(csv_path,rows)
            summary = dict(configuration=CFG, source_t_over_a=T0, tau_over_a=list(TAUS),
                           radii_over_a=list(RADII), axes=list(AXES), cutoffs=list(CUTS), mu=MU,
                           widths=list(WIDTHS), piter=10, observable="ordered complex source/sink matrix",
                           audit=audit, checks=checks, job_id=job, attempt=case.name, build_sha256=build,
                           eigenvalue_sha256=inputs["eigenvalue_sha256"], input_and_log_sha256=files,
                           csv_sha256=study.digest(csv_path))
            study.write(stage/"SUMMARY.json",summary)
            stage.rename(RESULTS)
        print("PASS n650: %d Gaussian rows, %d matched flat controls. Results: %s" %
              (checks["gaussian_rows"],checks["flat_controls"],RESULTS))


def report():
    if not RESULTS.exists():
        print("Awaiting the n650 Gaussian pilot.")
        return
    summary = checked_results()
    print("n650, source 90. %d complex rows including %d published flat-control matches." %
          (summary["checks"]["rows"],summary["checks"]["flat_controls"]))
    try:
        import numpy as np
    except ImportError:
        print("For the metric eigenvalues, run this report with NumPy on Stromboli.")
        return
    with (RESULTS/"correlators.csv").open(newline="") as stream:
        data = {(int(v["R"]),int(v["Nv"]),v["src"],v["sink"]):complex(float(v["re"]),float(v["im"]))
                for v in csv.DictReader(stream) if v["axis"]=="-1" and v["tau"]=="0" and v["src"]!="flat"}
    print("r/a   Nv   smallest eig.  largest eig.   condition (2-norm)")
    for r in RADII:
        for c in CUTS:
            mat = np.array([[data[r,c,s,k] for k in PROFILES] for s in PROFILES])
            scale = np.sqrt(mat.diagonal().real)
            normalized = mat / (scale[:,None]*scale[None,:])
            eig = np.linalg.eigvalsh((normalized + normalized.conj().T)*.5)
            cond = eig[-1]/eig[0] if eig[0]>0 else float("inf")
            print("%3d %4d %15.6g %13.6g %18.6g" % (r,c,eig[0],eig[-1],cond))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("spectrum","inputs","run","report"))
    args = parser.parse_args()
    if args.action=="spectrum":
        spectrum()
    elif args.action=="inputs":
        rec = physical()
        print("n650 ready: gauge, eigenvalue checksum and %d central eigenvector files." % len(rec["vectors"]))
    elif args.action=="run":
        run()
    else:
        report()


if __name__=="__main__":
    main()
