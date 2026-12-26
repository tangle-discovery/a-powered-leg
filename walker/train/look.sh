#!/bin/sh
# sh walker/train/look.sh : run inside a bundle (train/bundle.mjs), at its top. Every look at the powered walker, with the leg and the network that lie in the bundle: the choosing seed, the other legs its owners say it could be, the fair rule in both hardnesses, stopping, every mistake with its hour, and undoing each, a dead main board in a stumble. Rigid socket and soft side by side.
# Practice seeds only, unless COUNTED=1: then the two fair counts are run too, 1,000 events each, once (fair-rules.json); fair.mjs refuses them otherwise. NAME = what the network is called. PARTS = how many the mistakes are dealt to.
N=$(cd ../node22 2>/dev/null && pwd); [ -n "$N" ] && { chmod +x $N/node; export PATH=$N:$PATH LD_LIBRARY_PATH=$N; }; cd "$(dirname "$0")/walker" 2>/dev/null || cd walker || exit 1; node --version || exit 1; mkdir -p out; S=${SOFT:-400}; P=${PARTS:-36}
for g in grid rest; do node check/variants.mjs rigid 0 100 504 $g > out/variants-$g.txt 2>&1 & done
for d in rigid soft$S; do node $d/rehearse.mjs powered 100 504 > out/seed504-$d.txt 2>&1 & node check/stop.mjs $d 100 > out/stop-$d.txt 2>&1 &
  for s in 801 802 803 804; do node $d/fair.mjs 200 $s > out/fair-$d-$s.txt 2>&1 & HARD=1 node $d/fair.mjs 200 $s > out/hard-$d-$s.txt 2>&1 & done
  if [ "$COUNTED" = 1 ] && [ $d = rigid ]; then COUNT_ONCE=1 node $d/fair.mjs 1000 9301 > out/counted-fair.txt 2>&1 & COUNT_ONCE=1 HARD=1 node $d/fair.mjs 1000 9302 > out/counted-hard.txt 2>&1 & fi; done
node check/whole.mjs rigid > out/whole.txt 2>&1 &
mkdir -p rigid/check; cp check/board_dies.mjs check/shorted.mjs rigid/check/; (cd rigid && node check/board_dies.mjs ${DIES:-30} > ../out/dies.txt 2>&1) &
i=0; while [ $i -lt $P ]; do node check/mistakes_table.mjs rigid out/m-$i.json "${NAME:-?}" $i/$P > out/m-$i.txt 2>&1 & i=$((i+1)); done
wait; node check/mistakes_join.mjs out/mistakes.json out/m-?.json out/m-??.json > out/mistakes.txt 2>&1; node check/mistake_films.mjs rigid out/mistakes.json out/mistake-runs.json > out/undone.txt 2>&1; echo "undo test left with $?" >> out/undone.txt
tail -n 3 out/whole.txt out/seed504-*.txt out/stop-*.txt out/mistakes.txt out/undone.txt; grep -l "Error" out/*.txt && exit 1; [ -s out/mistakes.json ]
