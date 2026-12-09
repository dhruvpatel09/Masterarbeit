#!/usr/bin/env python3
"""Repeat the validated qX midpoint insertion across the dense campaign."""
import argparse
import csv
import fcntl
import hashlib
import os
from pathlib import Path
import re
import subprocess
import tempfile
import time

import measure
from measure import CFG, HERE, MIDPOINT, NV, OFFSETS, RADIUS, TAU, pilot

CONFIGS = tuple(pilot.CONFIGS)
BUILD = HERE / "build_ensemble"
RESULTS = HERE / "results" / "ensemble"
REPLAY = HERE / "published" / f"n{CFG}"
TUPLE_FIELDS = {"axis", "du", "dv", "Nsrc"}


def text_hash(data):
    return hashlib.sha256(data).hexdigest()


def result_inputs(cfg):
    result_dir = pilot.DENSE / "results" / f"n{cfg}"
    receipt = pilot.checked(cfg)
    if receipt is None:
        raise ValueError("missing validated dense Gaussian matrix")
    physical = pilot.physical(cfg)
    if physical["eigenvalue_sha256"] != receipt["eigenvalue_sha256"]:
        raise ValueError("saved modes differ from the dense measurement")
    attempt = receipt["attempt"]
    if not re.fullmatch(r"job_[0-9]+_[a-zA-Z0-9_]+", attempt):
        raise ValueError("invalid dense attempt name")
    mode_path = pilot.DENSE / "runs" / f"n{cfg}" / attempt / "eigenvalues.txt"
    try:
        modes = mode_path.read_bytes()
    except FileNotFoundError:
        if cfg not in pilot.pilot_inputs.CONFIGURATIONS:
            raise
        audit = pilot.pilot_inputs.central_text(cfg, "audit.out")
        values = pilot.pilot_inputs.eigenvalues(audit, cfg)
        modes = "".join("%d %d %d %.17g\n" % (cfg, t, mode, value)
                        for (t, mode), value in sorted(values.items())).encode("ascii")
    if text_hash(modes) != receipt["source_and_log_sha256"]["eigenvalues.txt"]:
        raise ValueError("saved eigenvalue table differs from the dense receipt")
    matrix = pilot.archived_matrix(cfg, result_dir / "correlators.csv")
    return physical, modes, receipt, matrix


def replay_rows(coeff_sha, receipt):
    control = measure.control_input(coeff_sha, receipt)[0]
    summary = pilot.study.read(REPLAY / "SUMMARY.json")
    path = REPLAY / "midpoint_primaries.csv"
    if (summary["status"] != "PASS" or summary["anchor_sha256"] != coeff_sha
            or summary["csv_sha256"] != pilot.study.digest(path)):
        raise ValueError("published midpoint result differs from its receipt")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    return control, rows, summary["csv_sha256"]


def verify_replay(rows, original):
    if len(rows) != len(original):
        raise ValueError("n650 replay row count differs")
    for observed, expected in zip(rows, original):
        for field, value in observed.items():
            if field in TUPLE_FIELDS:
                if value != int(expected[field]):
                    raise ValueError("n650 replay geometry differs")
            else:
                pilot.legacy.near(value, float(expected[field]))


def run(cfg, job):
    result = RESULTS / f"n{cfg}"
    runs = HERE / "runs" / "ensemble" / f"n{cfg}"
    runs.mkdir(parents=True, exist_ok=True)
    with (runs / "active.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        started = time.monotonic()
        subprocess.run(["sha256sum", "--quiet", "-c", "manifest.sha256"], cwd=str(BUILD), check=True)
        build_sha = pilot.study.digest(BUILD / "manifest.sha256")
        coeffs, coeff_sha, training = pilot.anchors()
        if result.exists():
            existing = validate_result(cfg)
            if (existing["anchor_sha256"], existing["build_manifest_sha256"]) != (coeff_sha, build_sha):
                raise ValueError("existing result uses another vector or scanner build")
            print(f"n{cfg}: reused validated ensemble result", flush=True)
            return

        physical, modes, receipt, matrix = result_inputs(cfg)
        control, original, replay_sha = replay_rows(coeff_sha, receipt) if cfg == CFG else (None, None, None)
        attempt = Path(tempfile.mkdtemp(prefix=f"job_{job}_", dir=str(runs)))
        eigpath, vector = attempt / "eigenvalues.txt", attempt / "coefficients.txt"
        eigpath.write_bytes(modes)
        vector.write_text("".join(f"{name} {coeffs[name].real:.17g} {coeffs[name].imag:.17g}\n"
                                  for name in pilot.PROFILES))
        env = dict(os.environ, QX_CFG=str(cfg), HYP_PITER=str(pilot.PITER),
                   QX_ROOT=str(Path(physical["gauge"]["path"]).parent), EVROOT=physical["vector_root"])
        output = attempt / "scan.out"
        with output.open("x") as stdout, (attempt / "scan.err").open("x") as stderr:
            subprocess.run(["mpiexec", "-n", "64", str(BUILD / "scan"), str(eigpath), str(vector)],
                           env=env, stdout=stdout, stderr=stderr, check=True)
        rows, means, identity = measure.read_comparison(output.read_text(), matrix, coeffs, control, cfg)
        if original is not None:
            verify_replay(rows, original)
        matrix_path = pilot.DENSE / "results" / f"n{cfg}" / "correlators.csv"
        if (pilot.physical(cfg) != physical or pilot.study.digest(matrix_path) != receipt["csv_sha256"]
                or pilot.study.digest(pilot.COEFFICIENTS / "anchor_coefficients.csv") != coeff_sha):
            raise ValueError("configuration inputs changed during the measurement")

        RESULTS.mkdir(parents=True, exist_ok=True)
        elapsed = time.monotonic() - started
        with tempfile.TemporaryDirectory(prefix=".result.", dir=str(RESULTS)) as tmp:
            stage = Path(tmp) / f"n{cfg}"
            stage.mkdir()
            table = stage / "midpoint_primaries.csv"
            pilot.study.csv_write(table, rows)
            pilot.study.write(stage / "SUMMARY.json", dict(
                status="PASS", configuration=cfg, job_id=job, attempt=attempt.name, elapsed_seconds=elapsed,
                r_over_a=RADIUS, t0=pilot.T0, tau=TAU, time_midpoint=MIDPOINT, Nv=NV,
                piter=pilot.PITER, reference=training["reference"], training=training["training"],
                anchor_sha256=coeff_sha, offset_min=-4, offset_max=4, probe_rows=len(rows),
                clover_means=means, clover_trace_identity_max=identity,
                dense_matrix_csv_sha256=receipt["csv_sha256"], eigenvalue_table_sha256=text_hash(modes),
                replay_csv_sha256=replay_sha, build_manifest_sha256=build_sha,
                log_sha256=pilot.study.digest(output), csv_sha256=pilot.study.digest(table)))
            stage.rename(result)
        print(f"PASS n{cfg}: {len(rows)} primaries in {elapsed:.1f}s", flush=True)


def validate_result(cfg):
    result = RESULTS / f"n{cfg}"
    summary = pilot.study.read(result / "SUMMARY.json")
    expected = dict(status="PASS", configuration=cfg, r_over_a=RADIUS, t0=pilot.T0,
                    tau=TAU, time_midpoint=MIDPOINT, Nv=NV, piter=pilot.PITER, reference=2,
                    training=8, offset_min=-4, offset_max=4, probe_rows=4*len(OFFSETS))
    if (any(summary.get(k) != v for k, v in expected.items())
            or summary["csv_sha256"] != pilot.study.digest(result / "midpoint_primaries.csv")):
        raise ValueError("invalid ensemble result or CSV checksum")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action")
    for name in ("preflight", "status"):
        command = commands.add_parser(name)
        command.add_argument("configs", type=int, nargs="+", choices=CONFIGS, metavar="CONFIG")
    commands.add_parser("run")
    args = parser.parse_args()

    if args.action == "preflight":
        _, coeff_sha, _ = pilot.anchors()
        for cfg in args.configs:
            _, _, receipt, _ = result_inputs(cfg)
            if cfg == CFG:
                replay_rows(coeff_sha, receipt)
            print(f"READY n{cfg} (array index {CONFIGS.index(cfg)})")
    elif args.action == "status":
        waiting = []
        for cfg in args.configs:
            if not (RESULTS / f"n{cfg}").exists():
                print(f"waiting n{cfg}")
                waiting.append(cfg)
                continue
            summary = validate_result(cfg)
            print(f"PASS n{cfg}: job {summary['job_id']}, {summary['elapsed_seconds']:.1f}s")
        if waiting:
            raise SystemExit(1)
    elif args.action == "run":
        job = os.environ.get("SLURM_JOB_ID", "")
        index = int(os.environ.get("SLURM_ARRAY_TASK_ID", "-1"))
        if (not re.fullmatch(r"[0-9]+", job) or not 0 <= index < len(CONFIGS)
                or os.environ.get("SLURM_NTASKS") != "64" or os.environ.get("SLURM_JOB_NUM_NODES") != "8"):
            raise ValueError("Expected a valid eight-node, 64-rank SuperMUC array task")
        run(CONFIGS[index], job)
    else:
        parser.error("choose preflight, run, or status")


if __name__ == "__main__":
    main()
