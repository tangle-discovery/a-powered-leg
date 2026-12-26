#!/bin/sh
# Makes page/room/ again: the empty workshop, its light and the film, all from v2/shoot.py. Needed when the workshop or its lamps change (page/build.mjs says so).
#   page/build/room.sh            on the farm (one card, two minutes)      page/build/room.sh here    on this computer, slow
set -e
. "$HOME/shop/env.sh"; export PATH="$HOME/shop/bin:$PATH"; ROOT=$(cd "$(dirname "$0")/../.." && pwd); W=$(mktemp -d); cd "$ROOT"; git archive "${AT:-HEAD}" v2 renders | (mkdir "$W/at"; tar x -C "$W/at"); mkdir "$W/at/page"; cp -r page/build "$W/at/page/"; cd "$W/at"      # from the last commit, not from files somebody is changing
BOX=$(python -I - <<'P'
import json,glob,numpy as np
lo=np.full(3,1e9); hi=-lo
for f in glob.glob("v2/out/*.json"):
    z=np.load(f.replace("/out/","/mesh/").replace(".json",".npz"))
    for q in json.load(open(f))["parts"]:
        V=z[q["id"]+":v"]/1000
        for t in np.array(q["T"]).reshape(-1,3,4): w=V@t[:,:3].T+t[:,3]; lo=np.minimum(lo,w.min(0)); hi=np.maximum(hi,w.max(0))
print(*np.round(np.r_[lo,hi],1))
P
)
if [ "$1" = here ]; then blender -b --python-exit-code 1 -P page/build/room.py -- "$W/o" $BOX 32
else
  mkdir -p "$W/v2" "$W/renders" "$W/page/build"; cp v2/*.py "$W/v2/"; cp renders/*.py renders/materials.json "$W/renders/"; cp page/build/room.py "$W/page/build/"; N=page-room-$(date +%H%M%S)
  (cd "$W"; farm run "$N" --gpus 1 --cpus 8 --send v2 renders page --get 'o/*' -- sh -c "FARM=1 blender -b --python-exit-code 1 -P page/build/room.py -- o $BOX 256"); farm wait "$N" | tail -3; cp -r "$HOME/lane/farm/done/$N/o" "$W/o"
fi
blender -b --python-exit-code 1 -P page/build/film.py -- "$W/o/film.npy" > /dev/null; python page/build/room_keep.py "$W/o" "$ROOT/page/room"; rm -r "$W"
