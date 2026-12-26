#!/bin/bash
# The cooling air of the leg, start to end:   bash analysis/air/run.sh <commit> [work folder]
# Nothing heavy runs on this computer: it packs the commit's shapes, sends jobs through `farm`, and puts the figures together.
#   grids   solids of that commit on every mesh, all triangles, the rooms: one job on processors
#   send    three meshes on one card, each begun from the coarser one (0.75, 0.7, 0.6 mm; at 1 mm the card's flow does not close). They are the second opinion: the flow and the heat that count are OpenFOAM's, on three meshes; three meshes in the second code (OpenFOAM) on processors: one job cuts them (cut), one solves them, each begun from the coarser one. All take the grids from the first job's folder
#   result  check.json, result.json, field.json and field.bin from what came back
# STAGE=grids|send|card|foam|foamsolve|result runs one of them. DP: push of each fan in the second code, Pa (150: 0.85 of the quoted curve at half a litre a second, the middle between the unlucky and the quoted fan). CASE: N as drawn; W0S the duct with ideal walls and an ideal closing at the knee's top (for tries only)
# FREE: mm of room air round the knee for the card (0: its flows need none). FOAMFREE: the same for the second code (heat of plate and ankle motor); 0 ends the model at z 485, so its knee figure is only the part of that motor below
set -e; H=$(cd "$(dirname "$0")" && pwd); REV=$(git -C "$H" rev-parse --short "${1:?commit}"); W=${2:-$HOME/v2/air/final_$REV}; CASE=${CASE:-N}; MESH=(${MESH:-0.75 0.7 0.6}); FOAM=(${FOAM:-1 0.75 0.6}); FREE=${FREE:-0}; FOAMFREE=${FOAMFREE:-0}; SEC=${SEC:-0.8}; DP=${DP:-150}; PROCS=${PROCS:-32}; S=${STAGE:-all}; FARM=${FARM:-farm}; T=${TAG:-}; mkdir -p "$W"; name(){ echo "air-$REV-$CASE$T-${1//./}"; }; GR=${GR:-air-$REV$T-grids}; DONE=${DONE:-$HOME/lane/farm/done}      # GR: grids of an earlier attempt on the same commit
if [ $S = all ] && [ "$(cat "$DONE/$GR/exit" 2>/dev/null)" = 0 ]; then echo "grids are there: $GR"; elif [ $S = all ] || [ $S = grids ]; then
  cd "$W"; mkdir -p $GR; cp "$H"/{duct,geom}.py "$H/duct_wall.npz" $GR/; X=; git -C "$H" ls-tree --name-only $REV -- "$(git -C "$H" rev-parse --show-toplevel)/v2/gaiter_shape.py" | grep -q . && X=v2/gaiter_shape.py
  git -C "$(git -C "$H" rev-parse --show-toplevel)" archive -o "$W/$GR/shapes.tar" $REV v2/out v2/mesh v2/layout.py v2/vents.json $X      # only what the cutting reads
  cat > $GR/go.sh <<X
cd $GR || exit 1; set -e; export AIR_TREE=\$PWD/shapes.tar CLOSED=1; mkdir -p w; cp duct_wall.npz w/
for h in $(echo 0.5 "${MESH[@]}" "${FOAM[@]}" | tr ' ' '\n' | sort -u | tr '\n' ' '); do python duct.py solid w $REV \$h; done; python duct.py skin w $REV; python duct.py rooms w > w/rooms.log; rm -r w/tree; ls -la w; echo $REV > w/ok
X
  $FARM run $GR --cpus 4 --hours 2 --send $GR --get "$GR/w/rooms.log" "$GR/w/openings.json" -- bash $GR/go.sh; [ $S = all ] && $FARM wait $GR; fi
if [ $S = all ] || [ $S = send ] || [ $S = card ]; then
  cd "$W"; n=$(name card); mkdir -p $n; cp "$H"/{net,duct,card,foamduct}.py $n/          # one card, mesh after mesh, each begun from the coarser one; a mesh that does not close ends early and is left out by final.py
  { printf 'cd %s || exit 1; export PYTHONPATH=$PWD/../site2 CLOSED=1 FREE=%s; G=../%s/w\ngrep -q %s $G/ok || { echo "no grids of commit %s"; exit 1; }\npython -c "import warp,xlb" > /dev/null 2>&1 || { echo "the packages warp-lang and xlb are missing in ../site2"; exit 1; }\nmkdir -p way; ln -sf $PWD/$G/*.npz way/; q(){ grep --line-buffered -vE "WARN|Module|^   |Warp 1|CUDA"; }; set -o pipefail; P=0\n' $n $FREE $GR $REV $REV
    for h in "${MESH[@]}"; do printf 'python duct.py run way %s %s %s $P 6 %s 2>&1 | q || exit 1; P=%s\n' $CASE $h $SEC $(python3 -c "print(round(.05*max($h,.7)/.7,4))") $h; done; } > $n/go.sh
  $FARM run $n --gpus 1 --cpus 4 --hours 10 --send $n --get "$n/way/${CASE}_0*.json" -- bash $n/go.sh; fi
nf=$(name foam); F=(env REV=$REV GRIDS=$GR/w CASE=$CASE CELLS="${FOAM[*]}" DP=$DP FREE=$FOAMFREE PROCS=$PROCS)
if [ $S = all ] || [ $S = send ] || [ $S = foam ]; then cd "$W"; mkdir -p $nf; cp "$H"/{foamleg,duct,gap,case,air,release,lines}.py "$H/foamleg.sh" $nf/
  $FARM run $nf-cut --cpus 4 --hours 3 --send $nf --get "$nf/cut*.log" -- "${F[@]}" bash $nf/foamleg.sh cut $nf; fi
if [ $S = all ] || [ $S = send ]; then $FARM wait $nf-cut || { echo "the cutting of the second code's meshes failed"; exit 1; }; fi
if [ $S = all ] || [ $S = send ] || [ $S = foamsolve ]; then cd "$W"; $FARM run $nf --cpus $PROCS --hours 8 --get "$nf/foam_*.json" "$nf/release_*.json" "$nf/field.*n" "$nf/c*/log" -- "${F[@]}" bash $nf/foamleg.sh solve $nf; fi
if [ $S = all ]; then $FARM wait $(name card) || echo "the card ended badly"; $FARM wait $nf || { echo "the second code ended badly"; exit 1; }; fi
if [ $S = all ] || [ $S = result ]; then
  D=$DONE; mkdir -p "$W/back"; rm -f "$W"/back/*.json; for h in "${MESH[@]}"; do n=$(name card); cp $D/$n/$n/way/${CASE}_$h.json "$W/back/card_$h.json" || echo "card, $h mm: no figures came back, this mesh is left out"; done
  for h in "${FOAM[@]}"; do cp $D/$nf/$nf/foam_$h.json $D/$nf/$nf/release_$h.json "$W/back/"; done
  python3 "$H/final.py" release "$W/back" $REV $CASE "$W/air_closed.json"; echo "figures for the sums: $W/air_closed.json"
  O=$W/out; [ $CASE = N ] && [ -z "$T" ] && grep -q '"state": "final"' "$W/air_closed.json" && O=$H; mkdir -p "$O"      # a try, or air that does not count, never touches the repository
  cp $D/$nf/$nf/field.json $D/$nf/$nf/field.bin "$O/"; python3 "$H/final.py" result "$W/back" $REV $CASE "$O"; python3 "$H/lines.py" check "$O"; echo "result.json, field.json, field.bin: $O"; fi
