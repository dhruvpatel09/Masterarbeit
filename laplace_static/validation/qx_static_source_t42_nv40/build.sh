#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
root="$(cd "$here/../../.." && pwd)"
cd "$root"
exec 9>"$here/.build.lock"
flock 9
if [[ -d "$here/build" ]]; then
    (cd "$here/build" && sha256sum --quiet -c manifest.sha256)
    echo 'Verified existing 40-mode follow-up build.'
    exit 0
fi
source env/supermuc.sh
temp_build="$(mktemp -d "$here/.build.XXXXXXXX")"
trap 'rm -rf -- "$temp_build"' EXIT
python3 "$here/focused_plan.py" "$temp_build"
reader="$root/dist/disteigvecshdf5/c"
solver="$root/solver/build_supermuc_qx_p1x4x4x4"
h5cc="$(command -v h5pcc)"
h5root="$(cd "$(dirname "$h5cc")/.." && pwd)"
if [[ -d "$h5root/lib" ]]; then h5lib="$h5root/lib"; else h5lib="$h5root/lib64"; fi
matrix="$root/laplace_static/validation/qx_static_matrix"
projection="$root/laplace_static/validation/hyp_projection_configs_qx_200_230"
flags=( -std=c11 -O2 -fopenmp -Wall -Wextra "-I$temp_build" "-I$root/solver/include"
        "-I$root/qcd/include" "-I$reader/include" "-I$h5root/include" "-I$projection" "-I$matrix" )
module list > "$temp_build/modules.txt" 2>&1
mpicc -show > "$temp_build/compiler.txt"
mpicc "${flags[@]}" -c "$reader/src/DistEigvecsHdf5Reader.c" -o "$temp_build/reader.o"
for name in audit scan; do
    mpicc "${flags[@]}" "$temp_build/$name.c" "$temp_build/reader.o" \
        -Wl,--start-group "$solver/libsolver.a" "$root/qcd/lib/libqcd.a" -Wl,--end-group \
        -L"$h5lib" -Wl,-rpath,"$h5lib" -lhdf5_hl -lhdf5 \
        -L"$MKLROOT/lib/intel64" -Wl,-rpath,"$MKLROOT/lib/intel64" -lmkl_rt -lpthread -ldl -lz -lm \
        -o "$temp_build/$name"
    ldd "$temp_build/$name" > "$temp_build/linked_$name.txt"
    if grep -Fq 'not found' "$temp_build/linked_$name.txt"; then cat "$temp_build/linked_$name.txt"; exit 1; fi
done
(cd "$temp_build" && sha256sum audit scan *.c *.h *.txt check_outputs.py ../{focused_plan.py,focused.diff,build.sh,campaign.py,paired.py} \
    ../../qx_static_source_t42/{study.py,short-window.diff} \
    "$reader/src/DistEigvecsHdf5Reader.c" "$solver/libsolver.a" "$root/qcd/lib/libqcd.a" \
    "$matrix/mixed_contractions.h" "$projection/su3_window.h" > manifest.sha256)
mv -T -- "$temp_build" "$here/build"
echo 'Built the saved-mode audit and fixed 40-mode follow-up scan.'
