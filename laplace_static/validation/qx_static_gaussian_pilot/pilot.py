#!/usr/bin/env python3
"""Measure and report the central qX Gaussian matrices."""
import argparse
import fcntl
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile

from checks import validate
from inputs import (AXES, CFG, CONFIGURATIONS, CUTS, HERE, MU, RADII, T0, TAUS, WIDTHS,
                    central_text, eigenvalues, physical, study, write_table)

BUILD = HERE / "build_central"
RUNS = HERE / "runs"
RESULTS = HERE / "results"


def spectrum(cfg=CFG):
    values = eigenvalues(central_text(cfg, "audit.out"), cfg)
    print("n%d t/a=96. Fraction of the squared endpoint-weight norm in modes 1 through 40." % cfg)
    for sigma in WIDTHS:
        w2 = [math.exp(-((values[96,i]-MU)/sigma)**2) for i in range(100)]
        print("sigma %.3f  %.6f%%" % (sigma,100*math.fsum(w2[:40])/math.fsum(w2)))


def result_dir(cfg):
    return RESULTS if cfg == CFG else HERE / "repeats" / ("n%d" % cfg)


def checked_results(cfg=CFG):
    dest = result_dir(cfg)
    summary = study.read(dest / "SUMMARY.json")
    expected = dict(configuration=cfg, source_t_over_a=T0, tau_over_a=list(TAUS), radii_over_a=list(RADII),
                    axes=list(AXES), cutoffs=list(CUTS), mu=MU, widths=list(WIDTHS), piter=10)
    if (any(summary.get(k) != v for k, v in expected.items()) or summary["audit"]["modes"] != 3300
            or summary["checks"]["gaussian_rows"] != 16896 or summary["checks"]["flat_controls"] != 1056):
        raise ValueError("Unexpected Gaussian result geometry or coverage for n%d" % cfg)
    if study.digest(dest / "correlators.csv") != summary["csv_sha256"]:
        raise ValueError("Committed CSV differs from the collected Gaussian result")
    return summary


def launch(name, arguments, env, case):
    with (case/(name+".out")).open("x") as out, (case/(name+".err")).open("x") as err:
        subprocess.run(["mpiexec","-n","64",str(BUILD/name)]+arguments, env=env,
                       stdout=out, stderr=err, check=True)


def run(cfg=CFG):
    job = os.environ.get("SLURM_JOB_ID", "")
    if (not re.fullmatch("[0-9]+",job) or os.environ.get("SLURM_NTASKS")!="64"
            or os.environ.get("SLURM_JOB_NUM_NODES")!="8"):
        raise ValueError("Run in the planned eight-node, 64-rank allocation")
    runs = RUNS if cfg == CFG else RUNS / ("n%d" % cfg)
    runs.mkdir(parents=True, exist_ok=True)
    dest = result_dir(cfg)
    with (runs/"active.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        previous = checked_results(cfg) if dest.exists() else None
        if cfg == CFG and previous is not None and "reference_job" not in previous:
            # The original n650 result predates the three-configuration scanner.
            legacy_manifest = HERE / "build/manifest.sha256"
            if legacy_manifest.is_file() and study.digest(legacy_manifest) != previous["build_sha256"]:
                raise ValueError("Recorded n650 build manifest differs from its result")
            print("Reused the validated original n650 result.")
            return
        subprocess.run(["sha256sum","--quiet","-c","manifest.sha256"],cwd=str(BUILD),check=True)
        build = study.digest(BUILD/"manifest.sha256")
        if previous is not None:
            if previous["build_sha256"] != build:
                raise ValueError("Existing Gaussian result belongs to a different build")
            print("Reused validated Gaussian result for n%d." % cfg)
            return
        case = Path(tempfile.mkdtemp(prefix="job_"+job+"_",dir=str(runs)))
        inputs = physical(cfg)
        study.write(case/"inputs.json",inputs)
        gauge = inputs["gauge"]["path"]
        env = dict(os.environ,QX_CFG=str(cfg),HYP_PITER="10",EVROOT=inputs["vector_root"],
                   QX_ROOT=str(Path(gauge).parent))
        print("Auditing 33 slices on n%d" % cfg,flush=True)
        launch("audit",[str(cfg),gauge,env["EVROOT"],inputs["eigenvalues"]["path"]],env,case)
        table = case/"eigenvalues.txt"
        audit = write_table(case/"audit.out",table,cfg)
        print("Measuring four Gaussian profiles at both cutoffs",flush=True)
        launch("scan",[str(table)],env,case)
        rows, checks = validate(case/"scan.out",cfg)
        if inputs != physical(cfg):
            raise ValueError("Inputs changed during this pilot")
        files = {p.name: study.digest(p) for p in case.iterdir() if p.is_file()}
        with tempfile.TemporaryDirectory(prefix=".results.",dir=str(HERE)) as tmp:
            stage = Path(tmp)/"results"
            stage.mkdir()
            csv_path = stage/"correlators.csv"
            study.csv_write(csv_path,rows)
            summary = dict(configuration=cfg, reference_job=5961383, source_t_over_a=T0, tau_over_a=list(TAUS),
                           radii_over_a=list(RADII), axes=list(AXES), cutoffs=list(CUTS), mu=MU,
                           widths=list(WIDTHS), piter=10, observable="ordered complex source/sink matrix",
                           audit=audit, checks=checks, job_id=job, attempt=case.name, build_sha256=build,
                           eigenvalue_sha256=inputs["eigenvalue_sha256"], input_and_log_sha256=files,
                           csv_sha256=study.digest(csv_path))
            study.write(stage/"SUMMARY.json",summary)
            dest.parent.mkdir(parents=True, exist_ok=True)
            stage.rename(dest)
        print("PASS n%d: %d Gaussian rows, %d matched flat controls. Results: %s" %
              (cfg, checks["gaussian_rows"],checks["flat_controls"],dest))


def report(cfg=CFG):
    dest = result_dir(cfg)
    if not dest.exists():
        print("Awaiting the n%d Gaussian pilot." % cfg)
        return
    summary = checked_results(cfg)
    print("n%d, source 90. %d complex rows including %d published flat-control matches." %
          (cfg,summary["checks"]["rows"],summary["checks"]["flat_controls"]))
    try:
        import numpy as np
    except ImportError:
        print("Run this report with NumPy to see the metric eigenvalues.")
        return
    from compare import normalized_metric, read_axis_average
    data = read_axis_average(dest/"correlators.csv")
    print("r/a   Nv   smallest eig.  largest eig.   condition (2-norm)")
    for r in RADII:
        for c in CUTS:
            eig = np.linalg.eigvalsh(normalized_metric(data, r, c))
            cond = eig[-1]/eig[0] if eig[0]>0 else float("inf")
            print("%3d %4d %15.6g %13.6g %18.6g" % (r,c,eig[0],eig[-1],cond))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("spectrum","inputs","run","report"))
    parser.add_argument("--cfg", type=int, choices=CONFIGURATIONS, default=CFG)
    args = parser.parse_args()
    if args.action=="spectrum":
        spectrum(args.cfg)
    elif args.action=="inputs":
        rec = physical(args.cfg)
        print("n%d ready: gauge, eigenvalue checksum and %d central eigenvector files." % (args.cfg, len(rec["vectors"])))
    elif args.action=="run":
        run(args.cfg)
    else:
        report(args.cfg)


if __name__=="__main__":
    main()
