#!/bin/bash
# tensors.sh <case folder with a mesh>   builds tensors.C and asks the packaged functions, first as shipped, then with transpose.so in front. AIR_N=<n>: on a case cut into n pieces
cd "$(dirname "$0")"; H=$PWD; E=${FOAM_ENV:-$HOME/shop/mamba/envs/foam}; S=$E/include/OpenFOAM-2412/src; B=${TMPDIR:-/tmp}/air_tensors; mkdir -p "$B"
O="-std=c++17 -m64 -pthread -DOPENFOAM=2412 -DWM_DP -DWM_LABEL_SIZE=32 -w -O0 -DNoRepository -ftemplate-depth-100 -I$S/finiteVolume/lnInclude -I$S/meshTools/lnInclude -I$S/OpenFOAM/lnInclude -I$S/OSspecific/POSIX/lnInclude -fPIC"
g++ $O -shared tensors.C -o "$B/libtensors.so" && g++ $O tensors_main.C -o "$B/tensors" -L$E/lib -L$E/lib/dummy -Wl,-rpath,$E/lib -Wl,-rpath,$E/lib/dummy -Wl,--allow-shlib-undefined -Wl,--no-as-needed -lcompressibleTurbulenceModels -lincompressibleTurbulenceModels -lturbulenceModels -lfiniteVolume -lmeshTools -lOpenFOAM "$B/libtensors.so" -lPstream -ldl -lm || exit 1
for w in 1 ""; do echo "== ${w:+as shipped}${w:-with transpose.so}" | sed 's/as shipped1/as shipped/'; AIR_NOFIX=$w "$H/../foam.sh" "$1" "$B/tensors" | grep -E "^(WRONG|right)"; done
