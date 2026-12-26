#!/bin/bash
# gap.sh <work folder> [name:key=value,key=value ...]   the slot behind the guards: flow check, flat channel on three meshes against the known solution, then the duct, each case on AIR_PROCS processors, AIR_JOBS at once
H=$(cd "$(dirname "$0")" && pwd); W=$1; shift; mkdir -p "$W"; W=$(cd "$W" && pwd); N=${AIR_PROCS:-4}
python "$H/guard.py" "$W/guard" || exit 1; python "$H/air.py" "$W" >/dev/null 2>&1
one(){ kind=${1%%:*}; kind=${kind%%_*}; n=${1%%:*}; d=$W/$n; [ -e "$d/done" ] && return; p=$N; case $1 in flat*|fins*|cloth_*) p=1;; esac; kind=${kind%3}
  python "$H/gap.py" $kind "$d" n=$p $(echo "${1#*:}" | tr , ' ') || return 1
  [ $kind != cloth ] || "$H/foam.sh" "$d" topoSet > "$d/log.topo" 2>&1
  if [ $p -gt 1 ]; then "$H/foam.sh" "$d" decomposePar -force > "$d/log.dec" 2>&1 && AIR_N=$p "$H/foam.sh" "$d" buoyantPimpleFoam > "$d/log" 2>&1 && "$H/foam.sh" "$d" reconstructPar -latestTime > "$d/log.rec" 2>&1 && rm -rf "$d"/processor[0-9]*
  else "$H/foam.sh" "$d" buoyantPimpleFoam > "$d/log" 2>&1; fi || { echo "FAILED $n"; tail -4 "$d/log"; return 1; }
  touch "$d/done"; python "$H/gapread.py" "$d" 2>/dev/null | sed "s#$W/##"; }
export -f one; export H W N
[ $# -gt 0 ] || set -- flat_10:cells=10 flat_14:cells=14 flat_20:cells=20 duct_10a:cells=10,lps=.75,entry=ankle duct_14a:cells=14,lps=.75,entry=ankle duct_20a:cells=20,lps=.75,entry=ankle duct_10b:cells=10,lps=1.5,entry=ankle duct_14b:cells=14,lps=1.5,entry=ankle duct_10w:cells=10,lps=.75 duct_10l:cells=10,lps=.75,entry=ankle,lever=1
printf '%s\n' "$@" | xargs -P ${AIR_JOBS:-1} -I{} bash -c 'one {}'
