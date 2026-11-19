"""Same-configuration comparisons at fixed physical separation on the four source positions."""
import csv
import io
import itertools
import json
import math
import sys

from study import (CUTOFFS, PILOT, PREFIX, PREVIOUS, RADII, SOURCE, TAUS,
                   open_previous, pin, quadratic, read)
sys.path.insert(0, str(PREVIOUS))
from common import delta_matrix, frobenius, normalized_matrix

CONTROLS = (58, 90, 122)


def put(matrices, row, cfg):
    t0, radius, tau, src, sink = (int(row[k]) for k in ("t0","R","tau","Nv_src","Nv_sink"))
    if int(row["t1"]) != t0+tau or row["axis"] != "-1" or row["piter"] != "10" or int(row["Nsrc"]) != 3*64**3:
        raise ValueError("Unmatched source, endpoint, axis or site count")
    group = matrices.setdefault((cfg,t0,radius,tau), {})
    if (sink,src) in group:
        raise ValueError("Duplicate ordered matrix entry")
    z = complex(float(row["L_RE"]), float(row["L_IM"]))
    if not (math.isfinite(z.real) and math.isfinite(z.imag)):
        raise ValueError("Nonfinite input matrix")
    group[sink,src] = z


def matrices_with_controls(new_rows):
    matrices = {}
    for row in new_rows:
        if int(row["t0"]) != SOURCE:
            raise ValueError("Wrong new source time")
        if row["axis"] == "-1":
            put(matrices, row, int(row["cfg"]))
    with pin("inputs/reference_t90_axis_average.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            if int(row["tau"]) in TAUS:
                put(matrices, row, int(row["configuration"]))
    with open_previous() as archive:
        member = PREFIX + "campaigns/pilot/matrix_correlators.csv"
        with archive.open(member) as raw, io.TextIOWrapper(raw, encoding="utf-8", newline="") as stream:
            for row in csv.DictReader(stream):
                if (row["axis"]=="-1" and row["piter"]=="10" and int(row["t0"]) in (58,122)
                        and int(row["tau"]) in TAUS):
                    put(matrices, row, int(row["cfg"]))
    expected = set(itertools.product(PILOT,(SOURCE,)+CONTROLS,RADII,TAUS))
    entries = set(itertools.product(CUTOFFS, repeat=2))
    if set(matrices) != expected or any(set(matrix) != entries for matrix in matrices.values()):
        raise ValueError("Incomplete source-position comparison grid")
    return matrices


def saved_modes_at_58(stream, cfg):
    spectrum = {}
    for line in stream:
        if not line.startswith("MODE "):
            continue
        row = dict(field.split("=",1) for field in line.split()[1:])
        if row["t"] != "58":
            continue
        mode = int(row["i"])
        if int(row["cfg"]) != cfg or mode in spectrum:
            raise ValueError("Wrong shared-slice identity")
        spectrum[mode] = float(row["lambda"])
    if set(spectrum) != set(range(100)):
        raise ValueError("Incomplete shared t/a=58 spectrum")
    return spectrum


def shared_audit_member(archive, index, cfg):
    case = PREFIX+"campaigns/pilot/case_%03d/" % index
    marker = json.loads(archive.read(case+"LATEST.json").decode())
    return case + marker["attempt"] + ("/audit97.out" if cfg == 650 else "/audit66.out")


def verify_shared_slice(cases):
    matched = 0
    with open_previous() as archive:
        for cfg, out in cases:
            member = shared_audit_member(archive,PILOT.index(cfg),cfg)
            with archive.open(member) as raw, io.TextIOWrapper(raw,encoding="utf-8") as historic:
                expected = saved_modes_at_58(historic,cfg)
            with (out/"audit.out").open() as stream:
                if saved_modes_at_58(stream,cfg) != expected:
                    raise ValueError("n%d shared t/a=58 eigenvalues differ from the earlier audit" % cfg)
            matched += len(expected)
    return matched


def published_projections():
    path = PREVIOUS / "results/position_projections.csv"
    values = {}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            t = int(row["tau"])
            if t in TAUS:
                key = (int(row["configuration"]),int(row["t0"]),int(row["R"]),row["basis"],int(row["anchor"]),t)
                if key in values:
                    raise ValueError("Duplicate published projection")
                values[key] = complex(float(row["Q_RE"]),float(row["Q_IM"]))
    return values


def compare(new_rows):
    vectors = read(pin("inputs/FIXED_SOURCES.json"))
    if (vectors["training_t0"] != 90 or
            sorted(vectors["training_configuration_labels"]) != sorted(set(range(100,801,10))-set(PILOT))):
        raise ValueError("Unexpected frozen-source training set")
    training = {}
    for item in vectors["source_candidates"]:
        key = (item["R"],item["basis"],item["anchor"])
        coeff = {n:complex(re,im) for n,re,im in zip(item["Nv"],item["coefficients_re"],item["coefficients_im"])}
        if key in training:
            raise ValueError("Duplicate frozen source")
        training[key] = coeff
    if set(training) != set(itertools.product(RADII,("pair","triple","full"),(4,6,8))):
        raise ValueError("Unexpected frozen source inventory")
    measured = matrices_with_controls(new_rows)
    published = published_projections()
    matrix_rows, projection_rows = [], []
    for cfg, radius in itertools.product(PILOT,RADII):
        diag = [measured[cfg,90,radius,0][n,n].real for n in CUTOFFS]
        for tau in TAUS:
            matrices = {pos: measured[cfg,pos,radius,tau] for pos in (SOURCE,)+CONTROLS}
            scaled = {pos: normalized_matrix([[m[k,s] for s in CUTOFFS] for k in CUTOFFS],diag)
                      for pos,m in matrices.items()}
            for pos in CONTROLS:
                fields = dict(configuration=cfg,R=radius,tau=tau,t0=SOURCE,t1=SOURCE+tau,
                              control_t0=pos,control_t1=pos+tau)
                norm = frobenius(scaled[pos])
                delta = frobenius(delta_matrix(scaled[SOURCE],scaled[pos]))
                matrix_rows.append(dict(fields,fixed_metric_delta_norm=delta,control_norm=norm,
                                        relative_delta=delta/norm if norm else ""))
                for basis, anchor in itertools.product(("pair","triple","full"),(4,6,8)):
                    coeff = training[radius,basis,anchor]
                    new, new_bound = quadratic(matrices[SOURCE],coeff)
                    old, bound = quadratic(matrices[pos],coeff)
                    if tau == 0 and (abs(new.imag)>new_bound or abs(old.imag)>bound):
                        raise ValueError("Equal-time projection has an imaginary component above roundoff")
                    original = published.pop((cfg,pos,radius,basis,anchor,tau))
                    if not math.isfinite(abs(original)) or abs(old-original) > 1e-29+bound:
                        raise ValueError("Frozen-source control disagrees with the published projection")
                    projection_rows.append(dict(fields,basis=basis,anchor=anchor,Q_RE=new.real,Q_IM=new.imag,
                                                control_RE=old.real,control_IM=old.imag,
                                                delta_RE=(new-old).real,delta_IM=(new-old).imag))
    if published:
        raise ValueError("Unused published projection in matched window")
    return matrix_rows, projection_rows
