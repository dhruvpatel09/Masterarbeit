"""Validate the unsymmetrized ordered matrices and both hard-cutoff replays."""
import itertools
import math

from inputs import AXES, CFG, CUTS, PROFILES, RADII, T0, TAUS, flat_references, legacy

PAIRS = tuple(itertools.product(PROFILES, repeat=2)) + (("flat", "flat"),)
KEYS = set(itertools.product(TAUS, RADII, AXES, CUTS, PAIRS))
DIRECT = set(itertools.product((0,4,16,32), RADII, (0,1,2), (0,4095)))


def validate(path, cfg=CFG):
    text = path.read_text()
    begin = legacy.rows(text, "PROFILE_BEGIN")
    end = legacy.rows(text, "PROFILE_END")
    expected = dict(cfg=str(cfg), piter="10", saved_Nv="100", cutoffs="40,100", mu="0.010",
                    sigma="0.004,0.007,0.010,0.040", ranks="64", grid="1x4x4x4", t0=str(T0),
                    tau_min="0", tau_max="32", radii="4,12,24,32", temporal_bc="open", hyp_steps="1")
    if len(begin)!=1 or any(begin[0].get(k)!=v for k,v in expected.items()):
        raise ValueError("Incorrect Gaussian scan metadata")
    if end != [dict(cfg=str(cfg),piter="10",records=str(len(KEYS)),status="PASS")]:
        raise ValueError("Incomplete Gaussian scan")
    change, preserved = (float(begin[0][k]) for k in ("temporal_change","preserved_change"))
    if not math.isfinite(change) or change<=1e-13 or not 0<=preserved<=1e-13:
        raise ValueError("Temporal HYP isolation failed")
    legacy.projection(text, cfg, 10)
    periodic = legacy.rows(text, "PERIODIC_ROUNDTRIP")
    if len(periodic)!=3 or {int(i["axis"]) for i in periodic if i["cells"]=="64" and i["status"]=="PASS"}!={0,1,2}:
        raise ValueError("Incomplete periodic translations")
    direct = legacy.rows(text, "PROFILE_DIRECT")
    samples = {(int(i["tau"]),int(i["R"]),int(i["axis"]),int(i["site"])) for i in direct}
    if (samples != DIRECT or len(direct) != len(DIRECT)
            or any(int(i["entries"]) != len(CUTS)*len(PAIRS)
                   or not 0<=float(i["max_error_over_tolerance"])<=1 for i in direct)):
        raise ValueError("Incomplete or inconsistent independent mode-pair sums")
    rows = legacy.rows(text, "PROFILE")
    matrices = {}
    for row in rows:
        tau,r,axis,cut = (int(row[k]) for k in ("tau","R","axis","Nv"))
        key = (tau, r, axis, cut, (row["src"],row["sink"]))
        z = complex(float(row["re"]),float(row["im"]))
        if (key in matrices or int(row["cfg"])!=cfg or int(row["t0"])!=T0 or int(row["t1"])!=T0+tau
                or int(row["Nsrc"])!=64**3*(3 if axis==-1 else 1)
                or not all(math.isfinite(x) for x in (z.real,z.imag))):
            raise ValueError("Incorrect source, endpoint, location count or correlator")
        if r==32 and abs(z.imag)>1e-18+1e-10*abs(z.real):
            raise ValueError("Half-box imaginary cancellation failed")
        matrices[key] = z
    if set(matrices)!=KEYS:
        raise ValueError("Missing or unexpected cutoff, width pair, radius, time or axis")
    refs = flat_references(cfg)
    max_difference = 0.
    pivots = []
    for key,z in matrices.items():
        t,r,a,c,pair = key
        if pair == ("flat","flat"):
            ref = refs[t,r,a,c]
            legacy.near(z.real,ref.real)
            legacy.near(z.imag,ref.imag)
            max_difference = max(max_difference,abs(z-ref))
        if a == -1:
            by_axis = [matrices[t,r,i,c,pair] for i in (0,1,2)]
            legacy.near(z.real, math.fsum(x.real for x in by_axis)/3)
            legacy.near(z.imag, math.fsum(x.imag for x in by_axis)/3)
    for r,a,c in itertools.product(RADII,AXES,CUTS):
        mat = [[matrices[0,r,a,c,(s,k)] for k in PROFILES] for s in PROFILES]
        scale = [mat[i][i].real for i in range(len(PROFILES))]
        if min(scale)<=0:
            raise ValueError("Nonpositive Gaussian equal-time diagonal")
        norm = [[z/math.sqrt(scale[i]*scale[j]) for j,z in enumerate(row)] for i,row in enumerate(mat)]
        pivots.append(legacy.equal_time_matrix(norm)["minimum_relative_pivot"])
    summary = dict(rows=len(rows), gaussian_rows=len(rows)-len(refs), flat_controls=len(refs),
                   max_flat_complex_difference=max_difference, checked_mode_pair_sums=len(DIRECT)*len(CUTS)*len(PAIRS),
                   normalized_equal_time_gram_checks=len(pivots), minimum_relative_gram_pivot=min(pivots))
    return rows, summary
