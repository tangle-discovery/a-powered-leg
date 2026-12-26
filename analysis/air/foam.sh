#!/bin/bash
# foam.sh <folder> <command ...>   runs one OpenFOAM program in that folder, here or on the farm. It goes through the crew's command `foam`, which puts the correction of the package's transpose fault in front (why: fix/REPORT.txt);
# where that command is missing, through our own build of the same correction, fix/transpose.so (fix/build.sh). Without either the flow is wrong, so it stops.
# AIR_N=<processes> runs it in parallel on a case already cut into so many pieces.   AIR_NOFIX=1: as the package ships it, only for guard.py.   AIR_OWNFIX=1: our own build even where `foam` is there
H=$(cd "$(dirname "$0")" && pwd); cd "$1" && shift; export OMP_NUM_THREADS=1; F=$(command -v foam || ls "$HOME/shop/bin/foam" 2>/dev/null)
[ "$1" != topoSet ] || AIR_NOFIX=1      # this one tool solves nothing and cannot start with the function in front
if [ -n "$F" ] && [ -z "$AIR_OWNFIX" ]; then [ -z "$AIR_NOFIX" ] || export FOAM_AS_SHIPPED=1; exec "$F" -n "${AIR_N:-1}" "$@"; fi
[ -e "$H/fix/transpose.so" ] || { echo "neither the command foam nor fix/transpose.so is here: the flow would be wrong"; exit 1; }
export AIR_FIX="$H/fix/transpose.so"; [ -z "$AIR_NOFIX" ] || AIR_FIX=
# the conda build finds its empty message library first; the real one goes before it in every parallel process
M=$HOME/shop/bin/micromamba; [ -x "$M" ] || M=micromamba; unset LD_LIBRARY_PATH; exec "$M" run -r "$HOME/shop/mamba" -n foam bash -c 'if [ "${AIR_N:-1}" -gt 1 ]; then export P=$(ls "$CONDA_PREFIX"/lib/mpich-*/libPstream.so); exec mpirun --bind-to none -np $AIR_N bash -c "LD_PRELOAD=\$AIR_FIX:\$P exec \"\$@\"" _ "$@" -parallel; else LD_PRELOAD=$AIR_FIX exec "$@"; fi' _ "$@"
