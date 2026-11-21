"""Per-configuration comparison with the published fixed diagonal at source 90."""
import csv
import math

from focused_plan import AXES, CALIBRATION, PARENT, RADII, TAUS, study
from parents import legacy

PILOT_CSV = PARENT / "results/matrix_correlators.csv"
PILOT_SHA = "0031596799371304e3d59e1ebf262aabc2ff4e56cb7d1a01a9eddf0d9ba0f20d"


def contraction(row):
    z = complex(float(row["L_RE"]), float(row["L_IM"]))
    if not (math.isfinite(z.real) and math.isfinite(z.imag)):
        raise ValueError("Nonfinite correlator")
    return z


def baseline(configs):
    ref = study.read(PARENT.parent / "qx_static_matrix/INPUTS.json")["reference"]
    path = study.ROOT / ref["path"]
    if study.digest(path) != ref["sha256"]:
        raise ValueError("Published central-source archive checksum mismatch")
    configs = set(configs)
    data = {cfg: {} for cfg in configs}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if (row["scheme"], row["piter"], row["Nv"], row["axis"]) != ("fixed", "10", "40", "-1"):
                continue
            cfg, r, t = (int(row[k]) for k in ("cfg", "R", "tau"))
            if cfg not in configs or r not in RADII or t not in TAUS:
                continue
            if row["t0"] != "90" or int(row["Nsrc"]) != 3 * 64**3 or (r, t) in data[cfg]:
                raise ValueError("Incorrect or duplicate source-90 match")
            data[cfg][r, t] = contraction(row)
    expected = {(r, t) for r in RADII for t in TAUS}
    if any(set(values) != expected for values in data.values()):
        raise ValueError("Missing matched source-90 data")
    return data, ref


def pilot_check(values):
    if study.digest(PILOT_CSV) != PILOT_SHA:
        raise ValueError("Committed 42-to-58 pilot matrix table changed")
    fields = ("R", "tau", "axis")
    observed = {tuple(int(row[k]) for k in fields): contraction(row) for row in values}
    checked = set()
    max_difference = 0.
    with PILOT_CSV.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if (row["cfg"], row["t0"], row["piter"], row["scheme"], row["Nv_src"], row["Nv_sink"]) != (
                    str(CALIBRATION), "42", "10", "fixed", "40", "40"):
                continue
            r, t, a = key = tuple(int(row[k]) for k in fields)
            if r not in RADII:
                continue
            if key in checked or int(row["t1"]) != 42 + t or key not in observed:
                raise ValueError("Incorrect pilot replay inventory")
            z, ref = observed[key], contraction(row)
            for component, reference in ((z.real, ref.real), (z.imag, ref.imag)):
                legacy.near(component, reference)
                max_difference = max(max_difference, abs(component-reference))
            checked.add(key)
    expected = {(r, t, a) for r in RADII for t in TAUS for a in AXES}
    if checked != expected or set(observed) != expected or len(values) != len(expected):
        raise ValueError("Incomplete pilot comparison")
    return dict(configuration=CALIBRATION, rows=len(checked), maximum_component_difference=max_difference,
                reference_sha256=PILOT_SHA)


def paired_rows(cfg, values, central):
    shifted = {(int(row["R"]),int(row["tau"])): contraction(row) for row in values if row["axis"] == "-1"}
    expected = {(r, t) for r in RADII for t in TAUS}
    if set(shifted) != expected or set(central) != expected:
        raise ValueError("Incomplete axis-averaged pair for n%d" % cfg)
    output = []
    for r in RADII:
        scale90, scale42 = central[r, 0].real, shifted[r, 0].real
        if min(scale90, scale42) <= 0:
            raise ValueError("Nonpositive equal-time normalization")
        for t in TAUS:
            a, b = shifted[r, t], central[r, t]
            output.append(dict(configuration=cfg, R_over_a=r, tau_over_a=t, t0_shifted=42, t0_reference=90,
                               Re42=a.real, Im42=a.imag, Re90=b.real, Im90=b.imag,
                               delta_Re=a.real-b.real, delta_Im=a.imag-b.imag,
                               delta_Re_over_Re90_0=(a.real-b.real)/scale90,
                               own_normalized_delta_Re=a.real/scale42-b.real/scale90))
    return output
