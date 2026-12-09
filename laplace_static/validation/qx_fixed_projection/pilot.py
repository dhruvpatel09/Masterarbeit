#!/usr/bin/env python3
"""Validate one optimized qX endpoint loop against the dense Gaussian matrix."""
import argparse
import csv
import hashlib
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
DENSE = HERE.parent / "qx_static_gaussian_dense"
ENSEMBLE = HERE.parent / "qx_static_gaussian_ensemble"
sys.path.insert(0, str(DENSE))
from campaign import checked, physical
from ensemble_inputs import (AXES, CONFIGS, PROFILES, RADII, T0, generate as dense_sources,
                             legacy, pilot_inputs, replace_once, study)

CFG, RADIUS, TAU, NV = 650, 4, 8, 100
PITER = 10
BUILD = HERE / "build"
COEFFICIENTS = ENSEMBLE / "results/ground_state_vectors_ref2_train8"
REFERENCE = ENSEMBLE / "published/fixed_projection_ref2_train8/SUMMARY.json"
ARCHIVED = DENSE / "results" / f"n{CFG}" / "correlators.csv"
RESULT = HERE / "results" / f"n{CFG}"
RTOL = 5e-12
ATOL = 1e-20


def generate(dest):
    dense_sources(dest)
    plan = dest / "matrix_plan.h"
    full_radii = ",".join(map(str, RADII))
    text = replace_once(plan.read_text(), f"matrix_radii[]={{{full_radii}}}", f"matrix_radii[]={{{RADIUS}}}")
    text = replace_once(text, "matrix_direct_taus[]={0,4,16,32}", f"matrix_direct_taus[]={{{TAU},4,16,32}}")
    plan.write_text(text)

    scan = dest / "scan.c"
    definitions = f"#define FIXED_R {RADIUS}\n#define FIXED_TAU {TAU}\n"
    replacements = [
        ('#include "measurement.h"', definitions + '#include "measurement.h"\n#include "fixed_measurement.h"'),
        ("profile_sums combined[NS/2+1] = {0};", "profile_sums combined[NS/2+1] = {0};\n    double fixed_sum[2] = {0.};"),
        ("for(int r=1;r<=32;r++)", "for(int r=1;r<=FIXED_R;r++)"),
        ("measure_radius(base, a, g->lV3, tau, r, axis, combined[r]);",
         "measure_radius(base, a, g->lV3, tau, r, axis, combined[r]);\n"
         "            measure_fixed(base, a, g->lV3, axis, fixed_sum);"),
        ("    free(base);", "    emit_fixed(-1, fixed_sum,3ULL*64*64*64);\n    free(base);"),
        ('fail(argc!=2 || piter!=10, "expected piter 10 and one eigenvalue table");',
         f'fail(argc!=3 || cfg!={CFG} || piter!={PITER}, "expected n{CFG}, piter {PITER}, eigenvalues, and coefficients");'),
        ("    load_weights(argv[1]);", "    load_weights(argv[1]);\n    load_fixed_weights(argv[2]);"),
        (f"tau_min=0 tau_max=32 radii={full_radii}", f"tau_min={TAU} tau_max={TAU} radii={RADIUS}"),
        ("profile_window_su3(&transport,cfg,piter,90,122,myid);",
         "profile_window_su3(&transport,cfg,piter,MATRIX_T0,MATRIX_T0+FIXED_TAU,myid);"),
        ("for(int tau=0;tau<=MATRIX_TMAX;tau++)measure(&transport,tau);", "measure(&transport,FIXED_TAU);"),
        ('records==GAUSSIAN_ROWS?"PASS":"FAIL"', 'records==4*pairs?"PASS":"FAIL"'),
        ('records!=GAUSSIAN_ROWS,"matrix record coverage"', 'records!=4*pairs,"matrix record coverage"'),
    ]
    text = scan.read_text()
    for before, after in replacements:
        text = replace_once(text, before, after)
    scan.write_text(text)


def finite(z):
    return math.isfinite(z.real) and math.isfinite(z.imag)


def anchors():
    summary = study.read(COEFFICIENTS / "SUMMARY.json")
    reference = study.read(REFERENCE)
    if (summary["configurations"] != list(CONFIGS)
            or summary["matrix_sha256"] != reference["matrix_sha256"]
            or summary["reference"] != reference["reference_separation"]
            or summary["training"] != reference["training_separation"]):
        raise ValueError("Fixed coefficients differ from the recorded full-cohort training setup")
    found = {}
    path = COEFFICIENTS / "anchor_coefficients.csv"
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if int(row["r_over_a"]) != RADIUS or int(row["omitted_configuration"]) != 0:
                continue
            key = row["profile"]
            value = complex(float(row["re"]), float(row["im"]))
            if key in found or not finite(value):
                raise ValueError("Duplicate or nonfinite fixed coefficient")
            found[key] = value
    if found.keys() != set(PROFILES) or not any(found.values()):
        raise ValueError("Expected a nonzero full-cohort coefficient vector in all four Gaussian profiles")
    return found, study.digest(path), summary


def geometry(row, cfg=CFG):
    axis = int(row["axis"])
    if ((int(row["cfg"]), int(row["t0"]), int(row["tau"]), int(row["R"]), int(row["Nv"]))
            != (cfg, T0, TAU, RADIUS, NV) or axis not in AXES
            or int(row["Nsrc"]) != 64**3 * (3 if axis == -1 else 1)):
        raise ValueError("Wrong loop geometry or source count")
    value = complex(float(row["re"]), float(row["im"]))
    if not finite(value):
        raise ValueError("Nonfinite loop")
    return axis, value


def matrix_rows(rows, cfg=CFG):
    pairs = {(src, sink) for src in PROFILES for sink in PROFILES} | {("flat", "flat")}
    result = {}
    for row in rows:
        axis, value = geometry(row, cfg)
        pair = row["src"], row["sink"]
        key = (axis, *pair)
        if pair not in pairs or key in result or int(row["t1"]) != T0 + TAU:
            raise ValueError("Incorrect or duplicate Gaussian matrix entry")
        result[key] = value
    if len(result) != len(AXES) * len(pairs):
        raise ValueError("Incomplete Gaussian matrix")
    return result


def archived_matrix(cfg=CFG, path=ARCHIVED):
    with path.open(newline="") as stream:
        return matrix_rows((row for row in csv.DictReader(stream)
                           if int(row["tau"]) == TAU and int(row["R"]) == RADIUS), cfg)


def projection(matrix, axis, coefficients):
    terms = [coefficients[sink].conjugate() * matrix[axis, src, sink] * coefficients[src]
             for src in PROFILES for sink in PROFILES]
    return sum(terms), sum(map(abs, terms))


def inputs():
    receipt = checked(CFG)
    if receipt is None:
        raise ValueError("Validated dense n650 result is required")
    physical_inputs = physical(CFG)
    if physical_inputs["eigenvalue_sha256"] != receipt["eigenvalue_sha256"]:
        raise ValueError("Saved n650 modes differ from the dense result")
    modes = pilot_inputs.eigenvalues(pilot_inputs.central_text(CFG, "audit.out"), CFG)
    eigenvalues = "".join("%d %d %d %.17g\n" % (CFG, t, mode, value)
                         for (t, mode), value in sorted(modes.items()))
    if hashlib.sha256(eigenvalues.encode("ascii")).hexdigest() != receipt["source_and_log_sha256"]["eigenvalues.txt"]:
        raise ValueError("Archived n650 spectrum differs from the dense measurement weights")
    coeffs, coeff_sha, training = anchors()
    return physical_inputs, eigenvalues, coeffs, coeff_sha, training, receipt, archived_matrix()


def compare(text, matrix, coefficients, cfg=CFG):
    markers = legacy.rows(text, "PROFILE_END")
    if markers != [dict(cfg=str(cfg), piter=str(PITER), records="68", status="PASS")]:
        raise ValueError("Scanner did not complete the Gaussian control")
    direct = legacy.rows(text, "PROFILE_DIRECT")
    sites = {(int(r["axis"]), int(r["site"])) for r in direct}
    if (len(direct) != 6 or sites != {(axis, site) for axis in range(3) for site in (0, 16**3-1)}
            or any((int(r["tau"]), int(r["R"]), int(r["entries"])) != (TAU, RADIUS, 17)
                   or not 0 <= float(r["max_error_over_tolerance"]) <= 1 for r in direct)):
        raise ValueError("Incomplete or failed direct perambulator checks")
    scanned = matrix_rows(legacy.rows(text, "PROFILE"), cfg)
    for key, old in matrix.items():
        new = scanned[key]
        legacy.near(new.real, old.real)
        legacy.near(new.imag, old.imag)

    observed = {}
    for row in legacy.rows(text, "FIXED_LOOP"):
        axis, value = geometry(row, cfg)
        if axis in observed:
            raise ValueError("Duplicate optimized loop")
        observed[axis] = value
    if observed.keys() != set(AXES):
        raise ValueError("Incomplete optimized-loop coverage")

    report = []
    for axis in AXES:
        expected, scale = projection(matrix, axis, coefficients)
        actual = observed[axis]
        error = abs(actual - expected)
        tolerance = ATOL + RTOL * scale
        if not math.isfinite(error) or not math.isfinite(tolerance) or error > tolerance:
            raise ValueError(f"Optimized loop mismatch on axis {axis}: {actual!r} versus {expected!r}, "
                             f"|difference|={error:.3e}, tolerance={tolerance:.3e}")
        report.append(dict(axis=axis, expected_re=expected.real, expected_im=expected.imag,
                           measured_re=actual.real, measured_im=actual.imag,
                           abs_difference=error, tolerance=tolerance))
    return report


def run():
    job = os.environ.get("SLURM_JOB_ID", "")
    if (not re.fullmatch(r"[0-9]+", job) or os.environ.get("SLURM_NTASKS") != "64"
            or os.environ.get("SLURM_JOB_NUM_NODES") != "8"):
        raise ValueError("Expected one eight-node, 64-rank SuperMUC job")
    if RESULT.exists():
        raise ValueError(f"Existing validated result at {RESULT}")
    subprocess.run(["sha256sum", "--quiet", "-c", "manifest.sha256"], cwd=str(BUILD), check=True)
    build_sha = study.digest(BUILD / "manifest.sha256")
    physical_inputs, eigenvalues, coeffs, coeff_sha, training, receipt, matrix = inputs()
    runs = HERE / "runs"
    runs.mkdir(exist_ok=True)
    attempt = Path(tempfile.mkdtemp(prefix=f"job_{job}_", dir=str(runs)))
    eigpath = attempt / "eigenvalues.txt"
    eigpath.write_text(eigenvalues, encoding="ascii")
    vector = attempt / "coefficients.txt"
    vector.write_text("".join(f"{p} {coeffs[p].real:.17g} {coeffs[p].imag:.17g}\n" for p in PROFILES))
    env = dict(os.environ, QX_CFG=str(CFG), HYP_PITER=str(PITER),
               QX_ROOT=str(Path(physical_inputs["gauge"]["path"]).parent),
               EVROOT=physical_inputs["vector_root"])
    stdout = attempt / "scan.out"
    with stdout.open("x") as out, (attempt / "scan.err").open("x") as err:
        subprocess.run(["mpiexec", "-n", "64", str(BUILD / "scan"), str(eigpath), str(vector)],
                       env=env, stdout=out, stderr=err, check=True)
    report = compare(stdout.read_text(), matrix, coeffs)
    if (physical(CFG) != physical_inputs or study.digest(COEFFICIENTS / "anchor_coefficients.csv") != coeff_sha
            or study.digest(ARCHIVED) != receipt["csv_sha256"]):
        raise ValueError("Inputs changed during the pilot")

    RESULT.parent.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".result.", dir=str(RESULT.parent)) as tmp:
        stage = Path(tmp) / "n650"
        stage.mkdir()
        study.csv_write(stage / "loop_comparison.csv", report)
        study.write(stage / "SUMMARY.json", dict(
            status="PASS", job_id=job, configuration=CFG, r_over_a=RADIUS,
            t0=T0, tau=TAU, time_midpoint=T0+TAU//2, Nv=NV, piter=PITER,
            training=training["training"], reference=training["reference"],
            anchor_sha256=coeff_sha, training_matrix_sha256=training["matrix_sha256"],
            dense_matrix_csv_sha256=receipt["csv_sha256"],
            eigenvalue_table_sha256=study.digest(eigpath),
            build_manifest_sha256=build_sha, log_sha256=study.digest(stdout), attempt=attempt.name))
        stage.rename(RESULT)
    print(f"PASS fixed qX loop, n{CFG}, r/a={RADIUS}, tau/a={TAU}; four archived projections agree")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action")
    commands.add_parser("generate").add_argument("directory", type=Path)
    commands.add_parser("preflight")
    commands.add_parser("run")
    args = parser.parse_args()
    if args.action == "generate":
        generate(args.directory)
    elif args.action == "preflight":
        _, _, coeffs, _, _, _, matrix = inputs()
        print(f"READY n{CFG}, r/a={RADIUS}, tau/a={TAU}, uninserted fixed-vector loop")
        for axis in AXES:
            value, _ = projection(matrix, axis, coeffs)
            print(f"axis={axis:2d} archived projection re={value.real:.17e} im={value.imag:.17e}")
    elif args.action == "run":
        run()
    else:
        parser.error("choose generate, preflight, or run")


if __name__ == "__main__":
    main()
