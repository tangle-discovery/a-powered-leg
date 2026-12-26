#!/bin/sh
# The one full run, on a named commit, on the shared machine or here.   bash analysis/leg2/full_farm.sh COMMIT [--here] [--trial]
#   COMMIT    solids, records and sums exactly as in that commit
#   --here    on this computer with 4 processes, no farm; waits for the crew's one heavy place (v2/slot.py)
#   --trial   runs although the air is not released by its owner (air_closed.json); the numbers stay marked provisional
#   --air=FILE        the air's figures from FILE instead of the commit's analysis/leg2/air_closed.json
#   --programs=REV    the sums' programs from another commit, for tries on older solids
# Sends design files only: v2/out, v2/mesh, v2/layout.py, order/*.json, analysis/{leg2,gait}, analysis/air/film_outside.json. CPUS=48 HOURS=4 change what it asks for.
# Leaves the new files in ~/v2/farm/NAME/ and prints how to take them over; it changes nothing in the repository.
set -e
R=$(cd "$(dirname "$0")/../.." && pwd); C=; HERE=; TRIAL=; AIR=; P=
for a in "$@"; do case "$a" in --here) HERE=1;; --trial) TRIAL=1;; --air=*) AIR=$(realpath "${a#*=}");; --programs=*) P=${a#*=};; -*) sed -n '2,10p' "$0"; exit 2;; *) C=$a;; esac; done
[ -n "$C" ] || { sed -n '2,10p' "$0"; exit 2; }
C=$(git -C "$R" rev-parse --short "$C^{commit}"); B=$HOME/v2/farm; N=sums-$C-$(date +%d%H%M%S); mkdir -p "$B/$N"
for q in "$C v2/out v2/mesh v2/layout.py order" "${P:-$C} analysis/leg2 analysis/gait analysis/air/film_outside.json"; do git -C "$R" archive $q | tar -x -C "$B/$N" --exclude='*.npz.xz' --exclude='*.png' --exclude='order/tests'; done
[ -z "$AIR" ] || cp "$AIR" "$B/$N/analysis/leg2/air_closed.json"
if [ -z "$TRIAL" ]; then python3 - "$B/$N/analysis/leg2/air_closed.json" <<'P' || exit 1
import json,sys
import os
if not os.path.exists(sys.argv[1]): sys.exit("this commit is older than the full run's program: name a later one")
a=json.load(open(sys.argv[1]))
if a["state"]!="final" or not a["released_by"]: sys.exit("not started: the air in this commit is not released by its owner (analysis/leg2/air_closed.json); --trial runs all the same")
P
fi
cat > "$B/$N/go.sh" <<E2
cd "\$(dirname "\$0")"; export LEG_COMMIT=$C OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python analysis/leg2/run.py > said.txt 2>&1; echo "code \$?" >> said.txt; mkdir -p new; for n in mass touch toes motor touch_rule drive old_knee hungry lighter full headline; do cp analysis/leg2/\$n.json new/; done; tail -3 said.txt
E2
if [ -n "$HERE" ]; then . "$HOME/shop/env.sh"; unset FARM_CPUS; python "$R/v2/slot.py" check env FARM_CPUS=4 sh "$B/$N/go.sh"; D=$B/$N
else cd "$B"; farm run "$N" --cpus "${CPUS:-48}" --hours "${HOURS:-4}" --send "$N" --get "$N/new/*" "$N/said.txt" -- sh "$N/go.sh"; farm wait "$N"; D=$HOME/lane/farm/done/$N/$N; fi
[ -e "$D/said.txt" ] || { echo "the full run came back without a word"; exit 1; }; tail -3 "$D/said.txt"; grep -h "FAIL\|broke\|^judged\|^weight" "$D/said.txt" | cut -c1-400 || true
grep -q "^FAILED.* broke" "$D/said.txt" && { echo "NOTHING TO TAKE OVER: a sum broke, the files in $D/new are partly old"; exit 1; }
echo "take over:  cp $D/new/*.json $R/analysis/leg2/"
