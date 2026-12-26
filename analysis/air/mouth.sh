#!/bin/bash
# mouth.sh <case folder> key=value ...   the heel's air mouth on the true shapes: mesh, cloth, solve on AIR_PROCS processors, read. MESH_ONLY=1 stops after the mesh
H=$(cd "$(dirname "$0")" && pwd); d=$1; shift; mkdir -p "$d"; d=$(cd "$d" && pwd); N=${AIR_PROCS:-8}; f="$H/foam.sh"; [ -e "$d/done" ] && exit 0
python "$H/guard.py" "$d.guard" || exit 1; python "$H/mouth.py" "$d" n=$N "$@" || exit 1; python "$H/air.py" "$d" || exit 1
"$f" "$d" blockMesh > "$d/log.block" 2>&1 && "$f" "$d" snappyHexMesh -overwrite > "$d/log.snappy" 2>&1 || { tail -5 "$d/log.snappy"; exit 1; }
"$f" "$d" checkMesh > "$d/log.check" 2>&1; grep -h "  cells:\|ortho.*Max\|Max skew\|Mesh OK\|Failed\|\*\*\*" "$d/log.check"
"$f" "$d" postProcess -func writeCellCentres -time 0 > "$d/log.C" 2>&1; python "$H/mouth.py" cloth "$d" || exit 1; rm -f "$d"/0/C*; "$f" "$d" topoSet > "$d/log.topo" 2>&1 || exit 1; [ -n "$MESH_ONLY" ] && exit 0
"$f" "$d" decomposePar -force > "$d/log.dec" 2>&1 || { tail -5 "$d/log.dec"; exit 1; }
if grep -q '"steady": 1' "$d/case.json"; then      # a gentle start: the first tenth of the steps with first-order schemes, then as set
  cp "$d/system/fvSchemes" "$d/schemes"; cp "$d/system/controlDict" "$d/control"; sed -i 's/div(phi,\([Uh]\)) bounded [^;]*;/div(phi,\1) bounded Gauss upwind;/g' "$d/system/fvSchemes"; E=$(sed -n 's/.*endTime \([0-9]*\).*/\1/p' "$d/control" | head -1); K=$((E/10)); sed -i "s/endTime $E[.0-9]*;/endTime $K;/; s/writeInterval $((E/4));/writeInterval $K;/" "$d/system/controlDict"
  AIR_N=$N "$f" "$d" buoyantSimpleFoam > "$d/log.start" 2>&1 || { grep -m3 -A6 "FATAL" "$d/log.start"; exit 1; }; cp "$d/schemes" "$d/system/fvSchemes"; cp "$d/control" "$d/system/controlDict"
fi
AIR_N=$N "$f" "$d" $(grep -q '"steady": 1' "$d/case.json" && echo buoyantSimpleFoam || echo buoyantPimpleFoam) > "$d/log" 2>&1 && "$f" "$d" reconstructPar -latestTime > "$d/log.rec" 2>&1 || { tail -5 "$d/log"; exit 1; }
rm -rf "$d"/processor[0-9]*; touch "$d/done"; python "$H/gapread.py" "$d"
