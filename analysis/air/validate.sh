#!/bin/bash
# validate.sh <work folder>   the two published experiments, several meshes each, at most $AIR_JOBS (3) programs at once. A finished case is not run again.
H=$(cd "$(dirname "$0")" && pwd); mkdir -p "${1:-$HOME/v2/air}"; W=$(cd "${1:-$HOME/v2/air}" && pwd)/val; mkdir -p "$W"
one(){ d=$W/$1; shift; [ -e "$d/done" ] && exit 0; python "$H/case.py" "$1" "$d" "${@:2}" && python "$H/air.py" "$d" && "$H/foam.sh" "$d" blockMesh > "$d/log.mesh" 2>&1 && "$H/foam.sh" "$d" buoyantPimpleFoam > "$d/log" 2>&1 && touch "$d/done" && echo "done $d"; }
export -f one; export H W
python "$H/guard.py" "$W/guard" full || exit 1
(one box_1e4_20 box Ra=1e4 N=20); python "$H/result.py" gate "$W/box_1e4_20" || exit 1      # stops everything if the flow is wrong
{ for n in ${AIR_BOX:-40 80}; do for r in 1e4 1e5; do echo "box_${r}_$n box Ra=$r N=$n"; done; done; for c in ${AIR_CELLS:-2.5 1.77 1.25 0.885 0.625}; do for r in 1e4 5e4; do echo "annulus_${r}_$c annulus Ra=$r cell=$c"; done; echo "tube_$c tube cell=$c"; done; } | xargs -P "${AIR_JOBS:-3}" -L1 bash -c 'one "$@"' _
