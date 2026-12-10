#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
root="$(cd "$here/../../.." && pwd)"
cd "$root"
build_dir="$here/build"
generate_args=()
defines=()
case "$*" in
    "") ;;
    --ensemble)
        build_dir="$here/build_ensemble"
        generate_args=(--ensemble)
        ;;
    "--ensemble --with-trace")
        build_dir="$here/build_ensemble_trace"
        generate_args=(--ensemble)
        defines=(-DQX_MEASURE_TRACE)
        ;;
    *) echo "Usage: $0 [--ensemble [--with-trace]]" >&2; exit 2 ;;
esac
if [[ -d "$build_dir" ]]; then
    (cd "$build_dir" && sha256sum --quiet -c manifest.sha256)
    echo 'Verified existing midpoint-clover build.'
    exit 0
fi

source env/supermuc.sh
stage="$(mktemp -d "$here/.build.XXXXXXXX")"
trap 'rm -rf -- "$stage"' EXIT
python3 -B "$here/measure.py" generate "$stage" "${generate_args[@]}"

reader="$root/dist/disteigvecshdf5/c"
solver="$root/solver/build_supermuc_qx_p1x4x4x4"
projection="$root/laplace_static/validation/hyp_projection_configs_qx_200_230"
h5cc="$(command -v h5pcc)"
h5root="$(cd "$(dirname "$h5cc")/.." && pwd)"
if [[ -d "$h5root/lib" ]]; then h5lib="$h5root/lib"; else h5lib="$h5root/lib64"; fi
fixed="$here/../qx_fixed_projection"
clover="$here/../qx_clover_trace"
flags=(-std=c11 -O2 -fopenmp -Wall -Wextra "${defines[@]}" "-I$stage" "-I$here" "-I$fixed" "-I$clover" "-I$root/solver/include"
       "-I$root/qcd/include" "-I$reader/include" "-I$h5root/include" "-I$projection")
module list > "$stage/modules.txt" 2>&1
mpicc -show > "$stage/compiler.txt"
mpicc "${flags[@]}" -c "$reader/src/DistEigvecsHdf5Reader.c" -o "$stage/reader.o"
mpicc "${flags[@]}" "$stage/scan.c" "$stage/reader.o" \
    -Wl,--start-group "$solver/libsolver.a" "$root/qcd/lib/libqcd.a" -Wl,--end-group \
    -L"$h5lib" -Wl,-rpath,"$h5lib" -lhdf5_hl -lhdf5 \
    -L"$MKLROOT/lib/intel64" -Wl,-rpath,"$MKLROOT/lib/intel64" -lmkl_rt -lpthread -ldl -lz -lm \
    -o "$stage/scan"
ldd "$stage/scan" > "$stage/linked_scan.txt"
if grep -Fq 'not found' "$stage/linked_scan.txt"; then
    cat "$stage/linked_scan.txt"
    exit 1
fi
(cd "$stage" && sha256sum scan scan.c *.h *.txt ../{measure.py,midpoint_clover.h,build.sh} \
     "$fixed"/{pilot.py,fixed_kernel.h,fixed_measurement.h} "$clover/clover_trace.h" \
     "$reader/src/DistEigvecsHdf5Reader.c" "$solver/libsolver.a" "$root/qcd/lib/libqcd.a" \
     "$projection/su3_window.h" > manifest.sha256)
mv -T -- "$stage" "$build_dir"
printf 'Built the midpoint-clover scanner in %s.\n' "$build_dir"
