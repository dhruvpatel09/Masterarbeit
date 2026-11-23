#!/usr/bin/env python3
"""Compare the three central Gaussian measurements configuration by configuration."""
import csv

import numpy as np

from inputs import CONFIGURATIONS, CUTS, PROFILES, RADII, TAUS, WIDTHS


def read_axis_average(path):
    entries = {}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["axis"] != "-1":
                continue
            tau = int(row["tau"])
            source, sink = row["src"], row["sink"]
            if tau != 0 and source != sink:
                continue
            key = (int(row["R"]), int(row["Nv"]), tau, source, sink)
            if key in entries:
                raise ValueError("Duplicate axis-averaged matrix entry %r" % (key,))
            entries[key] = complex(float(row["re"]), float(row["im"]))
    return entries


def normalized_metric(entries, r, cutoff):
    matrix = np.array([[entries[r,cutoff,0,s,k] for k in PROFILES] for s in PROFILES])
    diagonal = matrix.diagonal().real
    if not np.isfinite(matrix).all() or np.any(diagonal <= 0):
        raise ValueError("Invalid equal-time matrix")
    scale = np.sqrt(diagonal)
    normalized = matrix / np.outer(scale, scale)
    return (normalized + normalized.conj().T) / 2


def condition(metric):
    eig = np.linalg.eigvalsh(metric)
    return eig[-1]/eig[0] if eig[0] > 0 else float("inf")


def signed_diagonal(entries, r, cutoff, profile):
    real = np.array([entries[r,cutoff,t,profile,profile].real for t in TAUS])
    if not np.isfinite(real).all() or real[0] <= 0:
        raise ValueError("Invalid measured diagonal")
    positive = real > 0
    pairs = np.count_nonzero(positive[8:32] & positive[9:33])
    first = np.flatnonzero(~positive)
    return pairs, str(first[0]) if first.size else "--", 100*real[16]/real[0], 100*real[32]/real[0]


def main():
    from pilot import checked_results, result_dir

    cases = {}
    for cfg in CONFIGURATIONS:
        checked_results(cfg)
        cases[cfg] = read_axis_average(result_dir(cfg) / "correlators.csv")
    print("Source 90, axis average. Cells show positive pairs out of 24 / first nonpositive time.")
    print("Pairs start at times 8 through 31. -- means positive through 32.")
    print("Last two columns give the 0.040 diagonal at times 16 and 32 in percent of its equal-time value.")
    print(" cfg  r/a   Nv   0.004   0.007   0.010   0.040    flat   0.040(16)%  0.040(32)%")
    for r in RADII:
        for cfg in CONFIGURATIONS:
            for cutoff in CUTS:
                signals = [signed_diagonal(cases[cfg], r, cutoff, s) for s in PROFILES + ("flat",)]
                cells = ["%2d/%2s" % (row[0], row[1]) for row in signals]
                broad = signals[PROFILES.index("g040")]
                print("%4d %4d %4d  %s %11.5g %11.5g" %
                      (cfg, r, cutoff, "  ".join(cells), broad[2], broad[3]))

    print("\nCondition number of the equal-time metric with unit diagonal.")
    print(" cfg  r/a   Nv        full  " + " ".join(" omit %.3f" % w for w in WIDTHS))
    for r in RADII:
        for cfg in CONFIGURATIONS:
            for cutoff in CUTS:
                metric = normalized_metric(cases[cfg], r, cutoff)
                values = [condition(metric)]
                for omitted in range(len(PROFILES)):
                    keep = [i for i in range(len(PROFILES)) if i != omitted]
                    values.append(condition(metric[np.ix_(keep, keep)]))
                print("%4d %4d %4d  " % (cfg, r, cutoff) + " ".join("%10.5g" % x for x in values))


if __name__ == "__main__":
    main()
