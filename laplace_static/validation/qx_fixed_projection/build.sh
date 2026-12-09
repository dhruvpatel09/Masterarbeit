#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
root="$(cd "$here/../../.." && pwd)"
cd "$root"
if [[ -d "$here/build" ]]; then
    (cd "$here/build" && sha256sum --quiet -c manifest.sha256)
    echo 'Verified existing fixed-projection build.'
    exit 0
fi

source env/supermuc.sh
stage="$(mktemp -d "$here/.build.XXXXXXXX")"
trap 'rm -rf -- "$stage"' EXIT
python3 -B "$here/pilot.py" generate "$stage"

reader="$root/dist/disteigvecshdf5/c"
solver="$root/solver/build_supermuc_qx_p1x4x4x4"
projection="$root/laplace_static/validation/hyp_projection_configs_qx_200_230"
h5cc="$(command -v h5pcc)"
h5root="$(cd "$(dirname "$h5cc")/.." && pwd)"
if [[ -d "$h5root/lib" ]]; then h5lib="$h5root/lib"; else h5lib="$h5root/lib64"; fi
flags=(-std=c11 -O2 -fopenmp -Wall -Wextra "-I$stage" "-I$here" "-I$root/solver/include"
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
(cd "$stage" && sha256sum scan scan.c *.h *.txt ../{pilot.py,fixed_kernel.h,fixed_measurement.h,build.sh} \
     "$reader/src/DistEigvecsHdf5Reader.c" "$solver/libsolver.a" "$root/qcd/lib/libqcd.a" \
     "$projection/su3_window.h" > manifest.sha256)
mv -T -- "$stage" "$here/build"
echo 'Built the n650 fixed-projection validation scanner.'
