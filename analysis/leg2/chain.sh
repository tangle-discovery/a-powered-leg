#!/bin/bash
# From one commit to every figure of air, weight, minutes and stairs, with that commit in them:   bash analysis/leg2/chain.sh COMMIT [--try]
#   1 analysis/air/run.sh          the solids on five grids, flows on the card (three meshes), flow and heat in OpenFOAM (three meshes)
#   2 analysis/air/final.py        the seven figures the sums take; "final" only when its written conditions hold
#   3 analysis/leg2/full_farm.sh   the full run on the same solids: weight, minutes, stairs, assumed numbers one by one, both forecasts judged, headline.json
#   4 takes the files over into analysis/leg2 and analysis/air, lays the temperatures into the page's lines of air, runs the checks. It commits nothing
# --try: case W0S (ideal duct walls and an ideal closing at the knee's top), results stay in the work folder, everything marked provisional
# From an earlier step: FROM=air|sums|take. TAG names a second attempt. Everything heavy runs on the farm; how long: analysis/leg2/HEAT-HOOK.md, "The chain"
set -e -o pipefail; H=$(cd "$(dirname "$0")" && pwd); R=$(cd "$H/../.." && pwd); C=$(git -C "$R" rev-parse --short "${1:?commit}^{commit}"); TRY=; [ "$2" = --try ] && TRY=1
W=${WORK:-$HOME/v2/air/final_$C}; mkdir -p "$W"; FROM=${FROM:-air}; t0=$(date +%s); say(){ echo "== $(( ($(date +%s)-t0)/60 )) min: $*"; }
if [ -n "$TRY" ]; then export TAG=${TAG:--try} CASE=${CASE:-W0S}; else export TAG=${TAG:-} CASE=${CASE:-N}; fi
[ -n "$TRY" ] || git -C "$R" diff --quiet HEAD -- analysis/air analysis/leg2/full.py analysis/leg2/headline.py analysis/leg2/run.py || { echo "programs of air or sums are changed and not committed: commit them first"; exit 1; }
if [ $FROM = air ]; then say "air of $C, case $CASE"; bash "$R/analysis/air/run.sh" $C "$W"; fi
if [ $FROM != take ]; then say "sums"
  if [ -n "$TRY" ]; then bash "$H/full_farm.sh" $C --trial --air="$W/air_closed.json" --programs=${PROGRAMS:-HEAD} | tee "$W/sums.log"
  else bash "$H/full_farm.sh" $C --air="$W/air_closed.json" --programs=${PROGRAMS:-$C} | tee "$W/sums.log"; fi; fi
N=$(sed -n 's/^take over:  cp \(.*\)\/\*.json .*/\1/p' "$W/sums.log" | tail -1); [ -e "$N/full.json" ] || { echo "the full run left no full.json"; exit 1; }
python3 - "$N/full.json" "$W/air_closed.json" $C <<'PY' || exit 1
import json,sys
f,a=(json.load(open(x)) for x in sys.argv[1:3]); c=sys.argv[3]; w=[f.get("solids_of_commit"),f["air"].get("commit"),a["commit"]]
if any(x!=c for x in w): sys.exit(f"NOT ONE COMMIT: solids {w[0]}, air in the sums {w[1]}, air {w[2]}, asked for {c}. Nothing taken over")
PY
say "taking over from $N"; . "$HOME/shop/env.sh"; export PYTHONDONTWRITEBYTECODE=1
if [ -n "$TRY" ]; then python "$R/analysis/air/lines.py" warm "$N/full.json" "$W/out"; python - "$N/headline.json" <<'PY'
import json,sys
p=json.load(open(sys.argv[1])); print("a try, nothing copied. headline:",len(p["numbers"]),"numbers; may be shown:",p["page"]["may_be_shown"],"; weight",{k:v["kg"] for k,v in p["page"]["weight"].items()})
PY
else cp "$N"/*.json "$H/"; cp "$W/air_closed.json" "$H/"; python "$R/analysis/air/lines.py" warm "$H/full.json"; python "$H/states.py" > /dev/null; python "$H/touch_rule.py" --check; python "$H/headline.py" --check; fi; say "done"
