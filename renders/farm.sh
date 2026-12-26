#!/bin/sh
# Renders on a machine with graphics cards, through the farm command:   renders/farm.sh RUN SHOT[,SHOT ...] [width] [samples]
# Freezes the person (PERSON_REV, a commit) and the present solids, sends only those, and leaves pictures and log in $PICTURES/RUN (default ~/pictures/RUN).
# SKETCH=folder/name,... adds drawings on trial; TRY='{...}' adds shots on trial (see v2/shoot.py). GPUS=4 shares the shots among four cards.
# JPG=1 develops the pictures over there and brings back only the JPEGs, no layered PNG. LINK=1 links the solids instead of copying them: only from a folder nobody rewrites, such as a clean clone.
# BLIND=1: the label without its line "DRAWN, NOT BUILT", for a blind judge only; renders/stamp.py keeps such a picture out of renders/.
# FRAME=0069 with FILM=walk: only the cloth of that one picture goes along, linked.
# FRAMES=from:to:step draws a film shot (film=... in v2/shoot.py), dealt out to GPUS cards; FILMOUT=name with JPG=1 brings back only name.mp4, 60 pictures a second. PER=3: so many Blenders share one card in a film, because a card draws for 1 s and then waits 4 s for the next scene. LIMIT: seconds a card may take (3000); a film whose first picture is empty, or that cannot be done in that time, ends itself after a few pictures.
# MOTION=walker/motion/name.json sends that motion along and the film shots use it (walkfilm, fallfilm, inside); FILM=name brings its solved cloth, which inside does not need.
# CPUS=64: no card, so many processors instead, for small trials while the cards are taken.
# CLOTH=20 first lets the cloth fall for new poses of the person, on so many processors and no card; it is kept in ~/person_out for the next run.
set -e; PO=${PERSON_DIR:-$HOME/person_out}      # PERSON_DIR: another folder with the person's solved cloth
ROOT=$(cd "$(dirname "$0")/.." && pwd); RUN=$1; SHOTS=$2; W=${3:-1600}; N=${4:-256}; G=${GPUS:-1}; [ -n "$SHOTS" ] || { sed -n 2,4p "$0"; exit 2; }
B=${PICTURES:-$HOME/pictures}/$RUN; mkdir -p "$(dirname "$B")"; mkdir "$B" || exit 1; J=look-$RUN; D=$B/$J; mkdir -p "$D/v2/out" "$D/mesh" "$D/sketch" "$D/renders" "$D/order" "$D/person_out/drape" "$D/pic"
cd "$ROOT"; python v2/shoot.py checkpose > "$B/pose.txt"; tail -2 "$B/pose.txt"
CLOTH_MAPS=$D/cloth python renders/layup.py > "$B/cloth_maps.txt"; git archive "${PERSON_REV:-HEAD}" person analysis/gait/gait.json | tar -x -C "$D"; cp v2/shoot.py v2/layout.py "$D/v2/"; cp renders/materials.json renders/marks.py renders/loomtree.py renders/layup.py "$D/renders/"
for m in socket knee kdrive adrive spring ankle foot battery boards frame covers loom; do cp "v2/out/$m.json" "$D/v2/out/"; cp "order/$m.json" "$D/order/"; cp ${LINK:+-l} "${V2_OUT:-$HOME/v2/out}/$m.npz" "$D/mesh/"; done
[ -d "$PO/drape" ] && ls -t "$PO"/drape/*.npz | head -${KEEP:-14} | while read -r q; do cp -p "$q" "$D/person_out/drape/"; done            # cloth already fallen
if [ -n "$FILM" ]; then mkdir -p "$D/person_out/film"; if [ -n "$FRAME" ]; then mkdir "$D/person_out/film/$FILM"; for q in $(for z in $FRAME; do echo "$z.npz"; done) done.txt poses.json; do cp -l "$PO/film/$FILM/$q" "$D/person_out/film/$FILM/"; done; else cp -r ${LINK:+-l} "$PO/film/$FILM"* "$D/person_out/film/"; fi; cp "$PO"/*.json "$PO"/sheet.txt "$PO"/shorts_*.png "$PO"/pocket_*.png "$D/person_out/" 2>/dev/null || true; fi      # FILM=walk: the cloth of a whole walk, solved before
python renders/stamp.py see "$D/mesh" "$D/v2/out" "$B" ${PERSON_REV:+"$PERSON_REV"}      # which leg this is, read off what is sent
[ -z "$MOTION" ] || { mkdir -p "$D/motion"; cp "$MOTION" "$D/motion/"; }
K=; for q in $(echo "$SKETCH" | tr , ' '); do cp "$q.npz" "$q.json" "$D/sketch/"; K="$K${K:+,}sketch/$(basename "$q")"; done
U=$G; [ -z "$FRAMES" ] || U=$((G * ${PER:-3})); LIST=$SHOTS; [ -z "$FRAMES" ] || LIST=$(for q in $(seq $U); do printf '%s,' "$SHOTS"; done | sed 's/,$//')
printf '%s' "${TRY:-{\}}" > "$D/try.json"
DEV=; [ -z "$JPG" ] || DEV="ls pic/*.png | sed 's/[.]png\$//' | xargs -P 8 -I@ python3 v2/shoot.py post @.png @.jpg;"      # (made here: inside the text below the shell would take the quotes away)
MOV=; [ -z "$FILMOUT" ] || MOV="ffmpeg -y -loglevel error -framerate 60 -pattern_type glob -i 'pic/${SHOTS}_*.jpg' -c:v libx264 -vf 'crop=trunc(iw/2)*2:trunc(ih/2)*2' -crf 17 -preset slow -pix_fmt yuv420p -movflags +faststart pic/$FILMOUT.mp4 || bad=1;"
cat > "$D/go.sh" <<S
cd "\$(dirname "\$0")"; export FARM=1 CLOTH_MAPS=cloth V2_OUT=mesh V2_JS=v2/out PERSON_OUT=person_out SKETCH=$K TRY="\$(cat try.json)" ${NOISE:+NOISE=$NOISE} ${BLIND:+BLIND=1} ${PERSIST:+PERSIST=$PERSIST} ${FRAMES:+FRAMES=$FRAMES} ${MOTION:+MOTION=motion/$(basename "$MOTION")}
bad=0; i=0; for s in $(echo "$LIST" | tr , '\n' | awk -v g="$U" '{a[(NR-1)%g]=a[(NR-1)%g] (a[(NR-1)%g]?",":"") $0} END{for(k=0;k<g;k++) if(a[k]) printf "%s ",a[k]}'); do ( [ $G -gt 1 ] && export CUDA_VISIBLE_DEVICES=\$((i % $G)); ${FRAMES:+export FRAMES=\$(( $(echo "$FRAMES" | cut -d: -f1) + i * $(echo "$FRAMES" | cut -d: -f3) )):$(echo "$FRAMES" | cut -d: -f2):$(( U * $(echo "$FRAMES" | cut -d: -f3) ));} LIMIT=${LIMIT:-3000} timeout ${LIMIT:-3000} blender -b --python-exit-code 1 -P v2/shoot.py -- \$s pic $W $N > pic/log\$i.txt 2>&1 || { echo "card \$i ended badly"; exit 1; } ) & i=\$((i+1)); p="\$p \$!"; done
for q in \$p; do wait \$q || bad=1; done; $DEV $MOV grep -ahE "rror|FAILED|Traceback|farm_gpu|first picture|s a picture|person:|not here|unknown|Time: |Saving" pic/log*.txt | grep -v Fra | tail -40; exit \$bad
S
cat >> "$D/cloth.sh" <<S
cd "\$(dirname "\$0")"; export DRAPE=1 FARM=1 V2_OUT=mesh V2_JS=v2/out PERSON_OUT=person_out TRY="\$(cat try.json)"; i=0
blender -b --python-exit-code 1 -P v2/shoot.py -- $SHOTS pic 2>&1 | grep -av "^Fra\|^Read\|^$"
S
sh -n "$D/go.sh" || { echo "the job's own script is wrong: $D/go.sh; nothing sent"; exit 1; }; [ -z "$DRY" ] || { echo "$D/go.sh"; exit 0; }      # DRY=1: make everything, send nothing
cd "$B"
if [ -n "$CLOTH" ]; then farm run "$J-cloth" --cpus "$CLOTH" --hours 1 --send "$J" --get "$J/person_out/drape/*" -- sh "$J/cloth.sh"; farm wait "$J-cloth" > "$B/cloth.txt" 2>&1 || true; tail -5 "$B/cloth.txt"; mkdir -p "$PO/drape"; for q in "$HOME/lane/farm/done/$J-cloth/$J/person_out/drape" ; do cp -n "$q"/*.npz "$PO/drape/"; cp "$q"/*.npz "$D/person_out/drape/"; done; fi      # the next job may run on another machine: everything is sent again
if [ -n "$CPUS" ]; then on="--cpus $CPUS"; else on="--gpus $G --cpus $((G*8))"; fi
farm run "$J" $on --hours "${HOURS:-1}" --send "$J" --get "$J/pic/$([ -n "$FILMOUT" ] && echo "$FILMOUT.mp4" || { [ -n "$JPG" ] && echo "*.jpg" || echo "*"; })" $([ -n "$JPG" ] && echo "$J/pic/log*.txt" || echo "$J/person_out/drape/*") -- sh "$J/go.sh"
r=0; farm wait "$J" > "$B/wait.txt" 2>&1 || r=1; grep -a "rror\|FAILED\|a picture\|first picture\|farm_gpu\|person:\|unknown\|ended" "$B/wait.txt" || true
P=$(find "$HOME/lane/farm/done/$J" -type d -name pic | head -1); [ -n "$P" ] && cp -lf "$P"/* "$B/"; mkdir -p "$PO/drape"; cp -n "$HOME/lane/farm/done/$J/$J"/person_out/drape/*.npz "$PO/drape/" 2>/dev/null || true; rm -r "$D"
cd "$ROOT"; if [ -n "$FRAMES" ]; then ls "$B" | grep -v "^log"; [ -z "$FILMOUT" ] || python renders/stamp.py drawn "$B" "$B/$FILMOUT.mp4"; exit $r; fi
for s in $(echo "$SHOTS" | tr , ' '); do if [ -n "$JPG" ] && [ -f "$B/$s.jpg" ]; then echo "$B/$s.jpg"; elif [ -f "$B/$s.png" ]; then python v2/shoot.py post "$B/$s.png" "$B/$s.jpg"; echo "$B/$s.jpg"; else echo "NO PICTURE: $s"; r=1; continue; fi; python renders/stamp.py drawn "$B" "$B/$s.jpg"; done; exit $r
