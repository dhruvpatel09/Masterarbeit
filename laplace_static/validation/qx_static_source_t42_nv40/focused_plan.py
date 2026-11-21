"""Fixed source positions, operators, configuration inventory and native geometry."""
import itertools
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / "qx_static_source_t42"
sys.path.insert(0, str(PARENT))
import study
from study import AXES, DIRECT_TAUS, BLOCK_TAUS, TAUS, TIMES, TMAX

CUTOFFS = (40,)
RADII = (4, 12)
SPEC = dict(label="t42_nv40", t0=42, piter=10)
CALIBRATION = 170
FIRST = (110, 210, 310, 410, 510, 610, 710, 800)
READY = tuple(n for n in range(110, 801, 10) if n not in study.PILOT)
TASKS = (CALIBRATION,) + FIRST + tuple(n for n in READY if n not in FIRST)
CONFIGS = frozenset(TASKS)
WAVES = {"first": FIRST, "all": READY}
NATIVE = HERE / "build"
RUNS = HERE / "runs"


def expected_keys():
    return set(itertools.product(CUTOFFS, CUTOFFS, TAUS, RADII, AXES))


def direct_keys():
    return set(itertools.product(CUTOFFS, CUTOFFS, DIRECT_TAUS, RADII, (0, 1, 2), (0, 4095)))


legacy_keys = direct_keys


def block_keys():
    return set(itertools.product(CUTOFFS, CUTOFFS, BLOCK_TAUS, RADII, (0, 1, 2)))


def generate(directory):
    study.generate(directory)
    subprocess.run(["patch", "--batch", "--fuzz=0", "-s", "-p1", "-i", str(HERE / "focused.diff")],
                   cwd=str(directory), check=True)
    fields = [("matrix_cutoffs", CUTOFFS), ("matrix_radii", RADII),
              ("matrix_direct_taus", DIRECT_TAUS), ("matrix_block_taus", BLOCK_TAUS),
              ("matrix_block_radii", RADII)]
    header = ["#define MATRIX_TMAX %d" % TMAX, "#define MATRIX_RECORDS %d" % len(expected_keys()),
              "#define MATRIX_NRADII %d" % len(RADII), "#define MATRIX_MAX_R %d" % max(RADII),
              "#define MATRIX_NBLOCK_RADII %d" % len(RADII)]
    for name, values in fields:
        header.append("static const int %s[]={%s};" % (name, ",".join(map(str, values))))
    header.append("static int matrix_contains(const int *v,int n,int x) {\n"
                  "    for(int i=0;i<n;i++) if(v[i]==x) return 1;\n    return 0;\n}")
    (directory / "matrix_plan.h").write_text("\n".join(header) + "\n")
    (directory / "source_time_plan.h").write_text(
        "static int source_time_scan_allowed(int cfg,int piter,int t0) {\n"
        "    return cfg>=110 && cfg<=800 && cfg%10==0 && cfg!=640 && cfg!=650 && piter==10 && t0==42;\n}\n")


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
