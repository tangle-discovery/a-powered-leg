#!/bin/bash
# build.sh   makes transpose.so from transpose.C. Needs g++ and the environment "foam" (its headers).
# Why: OpenFOAM 2412 as packaged by conda-forge (h946d6a9_1) turns tensor fields over wrongly inside the friction term of its flow solvers. Sliding-lid box, 20 cells, strongest back flow: -0.2193 as shipped, -0.2005 with this
# loaded first, -0.1996 with icoFoam, which has no such term. The square warm and cold box at Ra 1e4 went from 4.6 % low to 0.6 % high on 40 cells.
cd "$(dirname "$0")"; S=${FOAM_ENV:-$HOME/shop/mamba/envs/foam}/include/OpenFOAM-2412/src
g++ -std=c++17 -m64 -pthread -DOPENFOAM=2412 -DWM_DP -DWM_LABEL_SIZE=32 -O1 -w -DNoRepository -ftemplate-depth-100 -I$S/finiteVolume/lnInclude -I$S/meshTools/lnInclude -I$S/OpenFOAM/lnInclude -I$S/OSspecific/POSIX/lnInclude -ffile-prefix-map="$S"=foam -fmacro-prefix-map="$S"=foam -fPIC -shared transpose.C -o transpose.so && strip --strip-unneeded transpose.so
