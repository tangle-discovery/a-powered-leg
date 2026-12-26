#!/bin/bash
# leg.sh <case folder> key=value ...    one air case of the leg on $AIR_PROCS (3) processors: mesh, solve, put together. Keys: see leg() in case.py.
# AIR_KIND=inside: only the air inside the cover, see inside() in case.py.
# Started again on the same folder it carries on from the last written time (checkpoints four times a run). MESH_FROM=<folder> takes the mesh of a finished case.
H=$(cd "$(dirname "$0")" && pwd); d=$1; shift; N=${AIR_PROCS:-3}; f="$H/foam.sh"; [ -e "$d/done" ] && exit 0
[ -n "$AIR_GUARDED" ] || python "$H/guard.py" "$d.guard" || exit 1      # is the flow right on this computer?
par(){ AIR_N=$N "$f" "$d" "$@"; }
if [ ! -e "$d/meshed" ]; then
  mkdir -p "$d"; python "$H/case.py" "${AIR_KIND:-leg}" "$d" "$@" n="$N" || exit 1; python "$H/air.py" "$d" || exit 1
  if [ -n "$MESH_FROM" ]; then rm -rf "$d/constant/polyMesh"; cp -r "$MESH_FROM/constant/polyMesh" "$d/constant/"
  else "$f" "$d" blockMesh > "$d/log.block" 2>&1 || exit 1; [ ! -e "$d/system/snappyHexMeshDict" ] || "$f" "$d" snappyHexMesh -overwrite > "$d/log.snappy" 2>&1 || exit 1; "$f" "$d" checkMesh > "$d/log.check" 2>&1; fi
  if [ "$AIR_KIND" = inside ]; then python "$H/case.py" openings "$d" || exit 1; fi
  touch "$d/meshed"
fi
[ -n "$MESH_ONLY" ] && exit 0
[ "$N" = 1 ] || [ "$(ls -d "$d"/processor* 2>/dev/null | wc -l)" = "$N" ] || { rm -rf "$d"/processor*; sed -i "s/numberOfSubdomains [0-9]*/numberOfSubdomains $N/" "$d/system/decomposeParDict"; "$f" "$d" decomposePar > "$d/log.dec" 2>&1 || exit 1; }
par buoyantPimpleFoam >> "$d/log" 2>&1 || exit 1
[ "$N" = 1 ] || "$f" "$d" reconstructPar -latestTime > "$d/log.rec" 2>&1 || exit 1
touch "$d/done"; echo "done $d"
