#!/bin/sh
# From computed motions to films of him wearing the leg, in one command, all on the farm:   person/film.sh walker/motion/walk.json [walker/motion/trip.json ...]
# For each motion: his cloth falls over the whole movement (cloth.film; measured: 4 minutes for 6 seconds of film with 24 processors, 23 for 4 seconds on another evening; drawing, 1920 wide: 18 to 19 s a picture for each Blender, three to a card; after its fourth picture a film that cannot be done in LIMIT ends itself), then the pictures are drawn with the shot SHOT of v2/shoot.py
# (left out: fallfilm when the file says he fell, else walkfilm), 60 a second. Home come only NAME.mp4, NAME.txt (whose motion it is, for the caption) and the logs, in $PICTURES/RUN (default ~/pictures/films).
# The farm takes no name twice, so each run carries its time; at its end the drawing job clears its own folder there. The cloth stays on the farm in film_cloth/; if the drawing lands on a machine where it does not lie, it is made again there. A motion whose file says DRAFT gives a film called DRAFT_NAME: for fitting, never to be shown.
# It refuses solids or a motion that are not committed; TRIAL=1 lets them through and calls the film TRIAL_NAME. First a small one, a few seconds long, to the end:   TRIAL=1 GPUS=1 FRAMES=0:240:40 W=640 N=24 person/film.sh walker/motion/able-walk.json
# The film: three seconds of title over the first picture (person/title.py), then the shots one after the other, each the whole motion at its true speed; the title's words stay small in the lower corner.
# SHOTS="whole near" (left out): whole is him from cap to boot, near the leg from knee to sole; far is SHOT as it stands, from the waist down; VIEWS='{"far":{...}}' puts other views in their place, in the words of v2/shoot.py.
# Cloth that leaves him ends the run (watch.py), and then nothing is drawn.
# Frozen: the person at PERSON_REV (HEAD), the solids as they are now. GPUS=2, PER=3 (Blenders to a card), PERSIST=1 (meshes that did not change stay on the card: two moments drawn with 1 and with 0 were the same but for 0.04 and 0.08 % of the points), LIMIT=18000 (seconds; a film that cannot be done in it ends itself), CPUS=24, W=1600 (width), N=96 (samples), FRAMES=0:60:1 for a piece, CRF=20 (smaller: a better picture and a larger file), KEEP=60 brings every 60th picture home too, ONLY=cloth to stop after the cloth.
set -e
[ -n "$1" ] || { sed -n 2,8p "$0"; exit 2; }
ROOT=$(cd "$(dirname "$0")/.." && pwd); R0=${PERSON_REV:-HEAD}; G=${GPUS:-2}; U=$((G * ${PER:-3})); OUT=${PICTURES:-$HOME/pictures}/${RUN:-films}; mkdir -p "$OUT"; OUT=$(cd "$OUT" && pwd); V=${SHOTS:-whole near}; SOME=; [ -z "$KEEP" ] || SOME="tar -cf pic/some.tar \$(ls pic/*.jpg | awk '(NR-1)%$KEEP==0');"; bad=0; LIST=; for m in "$@"; do LIST="$LIST $(realpath "$m")"; done
for m in $LIST; do
  n=$(basename "$m" .json); [ -f "$m" ] || { echo "no such motion: $m"; bad=1; continue; }
  set -- $(python3 -c "import json,sys; j=json.load(open(sys.argv[1])); print(len(j['angles']['hip_L']), 'fallfilm' if j.get('fell') else 'walkfilm', 'DRAFT_' if 'DRAFT' in j['source'] else '-')" "$m"); many=$1; s=${SHOT:-$2}; d=$3; [ "$d" != - ] || d=; [ -z "$TRIAL" ] || d=TRIAL_$d
  J=film_${n}_$(date -u +%d%H%M%S); P=$OUT/$J; mkdir "$P" || { echo "$P is there already: another run of the same film?"; bad=1; continue; }
  mkdir -p "$P/v2/out" "$P/mesh" "$P/renders" "$P/order" "$P/motion"; cd "$ROOT"; git archive "${PERSON_REV:-HEAD}" person analysis/gait/gait.json | tar -x -C "$P"; cp v2/shoot.py v2/layout.py "$P/v2/"; cp renders/materials.json renders/marks.py renders/loomtree.py renders/layup.py "$P/renders/"; cp "$m" "$P/motion/"
  for q in socket knee kdrive adrive spring ankle foot battery boards frame covers loom; do cp "v2/out/$q.json" "$P/v2/out/"; cp "order/$q.json" "$P/order/"; cp "${V2_OUT:-$HOME/v2/out}/$q.npz" "$P/mesh/"; done
  CLOTH_MAPS=$P/cloth python renders/layup.py > /dev/null; python renders/stamp.py see "$P/mesh" "$P/v2/out" "$P" "$R0"
  if [ -z "$TRIAL" ] && { grep -q '"uncommitted"' "$P/source.json" || ! git ls-files --error-unmatch "$m" > /dev/null 2>&1 || ! git diff --quiet HEAD -- "$m"; }; then echo "REFUSED: $n: solids or motion are not as committed (TRIAL=1 for a trial)"; rm -r "${P:?}"; bad=1; continue; fi
  VIEWS="$VIEWS" python3 - "$s" "$n" $V > "$P/try.json" <<'VIEWS_END'
import json, os, sys
base, name, *shots = sys.argv[1:]
views = {"far": {}, "near": dict(az=78, el=4., lens=100, box=((-400, -200, -23), (400, 200, 580)), focus=(0, 60, 380), look="High Contrast"), "whole": dict(box=((-500, -200, -23), (500, 200, 1830)), focus=(0, 60, 700), look="High Contrast")}
views.update(json.loads(os.environ.get("VIEWS") or "{}"))
print(json.dumps({f"{i}{v}": dict(views[v], base=base, film=f"motion/{name}.json") for i, v in enumerate(shots, 1)}))
VIEWS_END
  L=$(python3 -c "import json,sys; print(','.join(json.load(open(sys.argv[1]))))" "$P/try.json"); python3 person/title.py $(python3 -c "w=int(${W:-1600}*1.2); print(w//2*2, int(w/(16/9))//2*2)") "$P"
  cat > "$P/cloth.sh" <<CLOTH_END
cd "\$(dirname "\$0")"; mkdir -p ../film_cloth pic; export PERSON_OUT=\$(cd ../film_cloth && pwd)
blender -b --python-exit-code 1 -P person/film.py -- motion/$n.json > pic/cloth.txt 2>&1 || { tail -5 pic/cloth.txt; exit 1; }
[ -f ../film_cloth/film/$n/source.txt ] || { grep -a "arm" pic/cloth.txt; echo "no cloth was made"; exit 1; }
cp ../film_cloth/film/$n/source.txt pic/$n.txt; grep -a "points,\|arm to hip\|over the ground\|pictures" pic/cloth.txt
CLOTH_END
  cat > "$P/go.sh" <<GO_END
cd "\$(dirname "\$0")" || exit 1; sh cloth.sh || exit 1
export FARM=1 CLOTH_MAPS=cloth V2_OUT=mesh V2_JS=v2/out PERSON_OUT=\$(cd ../film_cloth && pwd) NOISE=${NOISE:-.02} PERSIST=${PERSIST:-1} TRY="\$(cat try.json)" LIMIT=${LIMIT:-18000}; F=${FRAMES:-0:$many:1}; a=\${F%%:*}; e=\${F#*:}; e=\${e%%:*}; k=\${F##*:}; bad=0
for i in \$(seq 0 $((U - 1))); do [ \$((a + i * k)) -lt \$e ] || continue; ( CUDA_VISIBLE_DEVICES=\$((i % $G)) FRAMES=\$((a + i * k)):\$e:\$(($U * k)) blender -b --python-exit-code 1 -P v2/shoot.py -- $L pic ${W:-1600} ${N:-96} > pic/log\$i.txt 2>&1 ) & p="\$p \$!"; done
for q in \$p; do wait \$q || bad=1; done; ls pic/*.png | xargs -P 14 -I{} sh -c 'python3 v2/shoot.py post "\$1" "\${1%.png}.jpg" && rm "\$1"' sh {}
have=\$(ls pic/*.jpg 2>/dev/null | wc -l); want=\$(((e - a + k - 1) / k * $(echo $V | wc -w))); echo "\$have pictures of \$want"
if [ \$have = \$want ] && [ \$bad = 0 ]; then sh join.sh -c:v libx264 -crf ${CRF:-20} -preset slow -pix_fmt yuv420p -movflags +faststart pic/unfinished.mp4 && mv pic/unfinished.mp4 pic/$d$n.mp4 || bad=1; else echo "PICTURES MISSING: no film"; bad=1; fi
grep -ahE "rror|Traceback|cannot|disagree" pic/log*.txt | grep -v Fra | head; $SOME rm -f pic/*.jpg; rm -r mesh cloth person analysis v2 renders order motion; exit \$bad      # its own folder: what is left are the few files that come home
GO_END
  python3 - $(echo "$L" | tr , ' ') > "$P/join.sh" <<'JOIN_END'
import sys
s = sys.argv[1:]; k = len(s); even = "crop=trunc(iw/2)*2:trunc(ih/2)*2,setsar=1,format=yuv444p"
print('first=$(ls pic/%s_*.jpg | head -1); ffmpeg -y -loglevel error -loop 1 -framerate 60 -t 3 -i "$first"' % s[0], *('-framerate 60 -pattern_type glob -i "pic/%s_*.jpg"' % q for q in s), "-i title.png -i line.png", end=" ")
print('-filter_complex "' + "".join(f"[{i}]{even}[v{i}];" for i in range(k + 1)) + f"[v0][{k+1}]overlay[t];[t]format=yuv444p[t2];" + "".join(f"[v{i}][{k+2}]overlay,format=yuv444p[w{i}];" for i in range(1, k + 1)) + "[t2]" + "".join(f"[w{i}]" for i in range(1, k + 1)) + f'concat=n={k+1}:v=1:a=0[o]" -map "[o]" -r 60 "$@"')
JOIN_END
  cd "$OUT"; farm run "$J-cloth" --cpus "${CPUS:-24}" --hours 4 --send "$J" --get "$J/pic/cloth.txt" "$J/pic/$n.txt" -- sh "$J/cloth.sh"; farm wait "$J-cloth" | tail -8 || bad=1
  if [ "$ONLY" != cloth ] && [ -f "$HOME/lane/farm/done/$J-cloth/$J/pic/$n.txt" ]; then farm run "$J" --gpus "$G" --cpus $((G * 8)) --hours 6 --send "$J" --get "$J/pic/$d$n.mp4" "$J/pic/$n.txt" "$J/pic/log0.txt" ${KEEP:+"$J/pic/some.tar"} -- sh "$J/go.sh"; farm wait "$J" | tail -8 || bad=1; fi
  for q in "$HOME/lane/farm/done/$J-cloth/$J/pic" "$HOME/lane/farm/done/$J/$J/pic"; do [ ! -d "$q" ] || cp "$q"/* "$OUT/"; done
  if [ -f "$OUT/$d$n.mp4" ]; then cp "$P/source.json" "$OUT/$n.source.json"; elif [ "$ONLY" != cloth ]; then echo "NO FILM: $n"; bad=1; fi; rm -r "${P:?}"
done; exit $bad
