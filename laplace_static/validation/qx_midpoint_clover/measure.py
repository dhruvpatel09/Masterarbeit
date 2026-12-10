#!/usr/bin/env python3
"""Measure traceless electric and magnetic clover insertions at the qX loop midpoint."""
import argparse
import csv
from itertools import product
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
FIXED = HERE.parent / "qx_fixed_projection"
sys.path.insert(0, str(FIXED))
import pilot

CFG, TAU, RADIUS, NV = pilot.CFG, pilot.TAU, pilot.RADIUS, pilot.NV
MIDPOINT = pilot.T0 + TAU // 2
OFFSETS = tuple(product(range(-4, 5), repeat=2))
FIELDS = ("E2", "LE2_RE", "LE2_IM", "B2", "LB2_RE", "LB2_IM")
TRACE_FIELDS = ("E2_TRACE", "LE2_TRACE_RE", "LE2_TRACE_IM",
                "B2_TRACE", "LB2_TRACE_RE", "LB2_TRACE_IM")
CONTROL = FIXED / "published" / f"n{CFG}"
BUILD = HERE / "build"
RESULT = HERE / "results" / f"n{CFG}"
SOURCES = 64**3


def generate(directory, ensemble=False):
    pilot.generate(directory)
    scan = directory / "scan.c"
    text = pilot.replace_once(scan.read_text(), '#include "fixed_measurement.h"',
                              '#include "midpoint_clover.h"\n#include "fixed_measurement.h"')
    text = pilot.replace_once(text, "qcd_initGaugeField(&original,&geo)||qcd_initGaugeField(&transport,&geo)",
                              "qcd_initGaugeField(&original,&geo)")
    text = pilot.replace_once(text, "    solver_parameters par={0};",
                              "    prepare_midpoint(&original);\n"
                              '    fail(qcd_initGaugeField(&transport,&geo),"transport allocation");\n'
                              "    solver_parameters par={0};")
    if ensemble:
        text = pilot.replace_once(
            text, f'cfg!={CFG} || ', '')
        text = pilot.replace_once(
            text, f'expected n{CFG}, piter {pilot.PITER}, eigenvalues, and coefficients',
            f'expected piter {pilot.PITER}, eigenvalues, and coefficients')
    scan.write_text(text)

    source = (FIXED / "fixed_measurement.h").read_text()
    source = pilot.replace_once(source, "    int bad = 0;\n    for (long site=0;",
                                "    midpoint_sums probes = {0}, probe_corrections = {0};\n"
                                "    int bad = 0;\n    for (long site=0;")
    source = pilot.replace_once(source, "        kahan_add(value.im, &local[1], &correction[1]);",
                                "        kahan_add(value.im, &local[1], &correction[1]);\n"
                                "        accumulate_midpoint(probes, probe_corrections, x[site].xyz, axis, value);")
    source = pilot.replace_once(source, "    emit_fixed(axis, global, count);",
                                "    emit_fixed(axis, global, count);\n"
                                "    emit_midpoint(axis, probes, count);")
    (directory / "fixed_measurement.h").write_text(source)


def control_input(coeff_sha, receipt):
    summary = pilot.study.read(CONTROL / "SUMMARY.json")
    expected = dict(status="PASS", configuration=CFG, r_over_a=RADIUS, t0=pilot.T0,
                    tau=TAU, time_midpoint=MIDPOINT, Nv=NV, piter=pilot.PITER,
                    anchor_sha256=coeff_sha, dense_matrix_csv_sha256=receipt["csv_sha256"],
                    eigenvalue_table_sha256=receipt["source_and_log_sha256"]["eigenvalues.txt"])
    if any(summary.get(key) != value for key, value in expected.items()):
        raise ValueError("Published fixed-vector loop provenance differs from the midpoint input")
    path = CONTROL / "loop_comparison.csv"
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 4 or {int(row["axis"]) for row in rows} != set(pilot.AXES):
        raise ValueError("Incomplete published loop check")
    values = {}
    for row in rows:
        expected_loop = complex(float(row["expected_re"]), float(row["expected_im"]))
        measured_loop = complex(float(row["measured_re"]), float(row["measured_im"]))
        tolerance = float(row["tolerance"])
        if (not pilot.finite(expected_loop) or not pilot.finite(measured_loop)
                or not math.isfinite(tolerance) or not 0 < tolerance
                or abs(measured_loop - expected_loop) > tolerance):
            raise ValueError("Invalid published loop check")
        values[int(row["axis"])] = measured_loop
    return values, pilot.study.digest(CONTROL / "SUMMARY.json"), pilot.study.digest(path)


def read_comparison(text, matrix, coeffs, control=None, cfg=CFG, with_trace=False):
    loop = {}
    for row in pilot.compare(text, matrix, coeffs, cfg):
        axis = row["axis"]
        value = complex(row["measured_re"], row["measured_im"])
        if control is not None and abs(value - control[axis]) > row["tolerance"]:
            raise ValueError(f"Midpoint run changed the fixed denominator on axis {axis}")
        loop[axis] = value

    background, = pilot.legacy.rows(text, "MIDPOINT_DENSITY")
    if (int(background["cfg"]), int(background["t"]), int(background["Nsite"])) != (cfg, MIDPOINT, SOURCES):
        raise ValueError("Wrong midpoint clover slice")
    identity = float(background["identity_max"])
    means = {field: float(background[field]) for field in ("E2", "B2")}
    if not 0 <= identity <= 1e-11 or any(not math.isfinite(v) or v <= 0 for v in means.values()):
        raise ValueError("Invalid traceless clover density")
    fields = FIELDS
    if with_trace:
        trace_means = {field: float(background[field]) for field in ("E2_TRACE", "B2_TRACE")}
        if any(not math.isfinite(v) or v < 0 for v in trace_means.values()):
            raise ValueError("Invalid clover trace-component density")
        means.update(trace_means)
        fields += TRACE_FIELDS
    probes = {}
    wanted = {(axis, du, dv) for axis in range(3) for du, dv in OFFSETS}
    for row in pilot.legacy.rows(text, "MIDPOINT_PROBE"):
        key = tuple(int(row[k]) for k in ("axis", "du", "dv"))
        if ((int(row["cfg"]), int(row["t"]), int(row["Nsrc"])) != (cfg, MIDPOINT, SOURCES)
                or key not in wanted or key in probes):
            raise ValueError("Incorrect or duplicate midpoint probe")
        values = {field: float(row[field]) for field in fields}
        if not all(math.isfinite(value) for value in values.values()):
            raise ValueError("Nonfinite midpoint primary")
        for field, mean in means.items():
            pilot.legacy.near(values[field], mean)
        probes[key] = values
    if probes.keys() != wanted:
        raise ValueError("Incomplete transverse-plane coverage")
    for du, dv in OFFSETS:
        probes[-1, du, dv] = {field: math.fsum(probes[a, du, dv][field] for a in range(3))/3
                              for field in fields}
    for component in ("real", "imag"):
        pilot.legacy.near(getattr(loop[-1], component),
                          math.fsum(getattr(loop[a], component) for a in range(3))/3)

    report = []
    for axis in pilot.AXES:
        for du, dv in OFFSETS:
            report.append(dict(axis=axis, du=du, dv=dv, Nsrc=SOURCES*(3 if axis == -1 else 1),
                               L_RE=loop[axis].real, L_IM=loop[axis].imag, **probes[axis, du, dv]))
    return report, means, identity


def preflight():
    inputs = pilot.inputs()
    controls = control_input(inputs[3], inputs[5])
    return inputs, controls


def run():
    job = os.environ.get("SLURM_JOB_ID", "")
    if (not re.fullmatch(r"[0-9]+", job) or os.environ.get("SLURM_NTASKS") != "64"
            or os.environ.get("SLURM_JOB_NUM_NODES") != "8"):
        raise ValueError("Expected one eight-node, 64-rank SuperMUC job")
    if RESULT.exists():
        raise ValueError(f"Existing validated result at {RESULT}")
    subprocess.run(["sha256sum", "--quiet", "-c", "manifest.sha256"], cwd=str(BUILD), check=True)
    (physical, eigenvalues, coeffs, coeff_sha, training, receipt, matrix), control = preflight()
    runs = HERE / "runs"
    runs.mkdir(exist_ok=True)
    attempt = Path(tempfile.mkdtemp(prefix=f"job_{job}_", dir=str(runs)))
    modes, vector = attempt / "eigenvalues.txt", attempt / "coefficients.txt"
    modes.write_text(eigenvalues, encoding="ascii")
    vector.write_text("".join(f"{name} {coeffs[name].real:.17g} {coeffs[name].imag:.17g}\n"
                              for name in pilot.PROFILES))
    env = dict(os.environ, QX_CFG=str(CFG), HYP_PITER=str(pilot.PITER),
               QX_ROOT=str(Path(physical["gauge"]["path"]).parent), EVROOT=physical["vector_root"])
    output = attempt / "scan.out"
    with output.open("x") as out, (attempt / "scan.err").open("x") as err:
        subprocess.run(["mpiexec", "-n", "64", str(BUILD/"scan"), str(modes), str(vector)],
                       env=env, stdout=out, stderr=err, check=True)
    rows, means, identity = read_comparison(output.read_text(), matrix, coeffs, control[0])
    if (pilot.physical(CFG) != physical or pilot.study.digest(pilot.COEFFICIENTS/"anchor_coefficients.csv") != coeff_sha
            or pilot.study.digest(pilot.ARCHIVED) != receipt["csv_sha256"]
            or control_input(coeff_sha, receipt) != control):
        raise ValueError("Inputs changed during the measurement")

    RESULT.parent.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".result.", dir=str(RESULT.parent)) as tmp:
        stage = Path(tmp) / f"n{CFG}"
        stage.mkdir()
        csv_path = stage/"midpoint_primaries.csv"
        pilot.study.csv_write(csv_path, rows)
        pilot.study.write(stage/"SUMMARY.json", dict(
            status="PASS", configuration=CFG, job_id=job, attempt=attempt.name,
            r_over_a=RADIUS, t0=pilot.T0, tau=TAU, time_midpoint=MIDPOINT, Nv=NV,
            piter=pilot.PITER, reference=training["reference"], training=training["training"],
            anchor_sha256=coeff_sha, offset_min=-4, offset_max=4, probe_rows=len(rows),
            clover_means=means, clover_trace_identity_max=identity,
            fixed_summary_sha256=control[1], fixed_comparison_sha256=control[2],
            build_manifest_sha256=pilot.study.digest(BUILD/"manifest.sha256"),
            log_sha256=pilot.study.digest(output), csv_sha256=pilot.study.digest(csv_path)))
        stage.rename(RESULT)
    print(f"PASS midpoint clover n{CFG}: {len(rows)} primary rows and matching fixed loops")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action")
    generator = actions.add_parser("generate")
    generator.add_argument("directory", type=Path)
    generator.add_argument("--ensemble", action="store_true")
    actions.add_parser("preflight")
    actions.add_parser("run")
    args = parser.parse_args()
    if args.action == "generate":
        generate(args.directory, args.ensemble)
    elif args.action == "preflight":
        preflight()
        print(f"READY n{CFG}, midpoint t/a={MIDPOINT}, 9 by 9 transverse offsets, validated loop")
    elif args.action == "run":
        run()
    else:
        parser.error("choose generate, preflight, or run")


if __name__ == "__main__":
    main()
