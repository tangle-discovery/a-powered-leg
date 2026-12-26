#!/bin/bash
# bash walker/named.sh COMMIT : everything the walker owes the named commit, in this order. Not before the lead has named it: it spends seed 509, a freeze seed, the gate's trips and the two fair counts, each once.
#   bash walker/named.sh --look : the same up to seed 509, and nothing is spent, nothing committed.
# Broken off, it is started again with the same words: what is done stays done. It stops at the first thing that is false and says so; a gate that is not passed is reported, not repeated.
[ -e ~/shop/env.sh ] && . ~/shop/env.sh; set -euo pipefail; cd "$(dirname "$0")/.."; W=walker; C=${1:?COMMIT or --look}; LOOK=; [ "$C" = --look ] && { LOOK=1; C=$(git rev-parse --short HEAD); }; C=$(git rev-parse --short "$C^{commit}"); LEG="v2/out v2/mesh v2/layout.py analysis/leg2 order/mistakes-drives.json"; NAME=leg; B=$W/farmjobs/named
# the farm has no node: the program itself and the libraries it names, without the system's own, are sent along
node22() { local n=$W/farmjobs/node22; [ -x $n/node ] || { mkdir -p $n; cp -L "$(command -v node)" $n/node; ldd $n/node | awk '$2=="=>"{print $3}' | grep -v '/lib\(c\|m\|dl\|rt\|pthread\)\.so' | xargs -I{} cp -L {} $n/; chmod -R u+w $n; }; }
one() { python3 v2/slot.py geo "$@"; }      # over a minute of one processor: one at a time for the whole crew
say() { echo; echo "== $*"; }; stop() { echo "STOPPED: $*"; exit 1; }
keep() { local m=$1; shift; git add "$@"; git diff --cached --quiet -- "$@" || flock ~/v2/git.lock git commit -q -m "$m
" -- "$@"; git log --oneline -1; }
say "1. the leg's numbers, from $C"
changed=$(git diff --name-only "$C" HEAD -- $LEG); [ -z "$changed" ] || stop "the leg has changed since $C: $(echo $changed | cut -c1-300)"
if [ -e $W/frozen/powered.json ]; then echo "already frozen: the leg's numbers stay as they were frozen"; else
  node $W/mkleg.mjs | tail -1; node $W/check/machine.mjs -w; node $W/train/parity.mjs; one node $W/test.mjs > $W/build/test.txt || { tail -20 $W/build/test.txt; stop "test.mjs"; }; tail -1 $W/build/test.txt
  node $W/rehearse.mjs powered 100 504 | tee $W/build/504.txt; n=$(sed -n 's/^powered, seed 504: \([0-9]*\) of 100.*/\1/p' $W/build/504.txt); [ "$n" -ge 90 ] || stop "$n of 100 on seed 504. Under 90 this leg makes the walk false: write the reason into PREDICTION.md and teach again; seed 509 stays unspent"
fi
rm -rf "./$B"; node $W/train/bundle.mjs - $B 0 400; node $B/walker/soft400/rehearse.mjs powered 100 504
[ -z "$LOOK" ] || { say "looked only: nothing spent, nothing committed"; exit 0; }
[ -e $W/frozen/powered.json ] || keep "Walker: the leg's numbers from the named commit $C" $W/src/legdata.js $W/README.md $W/MACHINE.md
say "2. seed 509, once"; [ -e $W/heldout/quoted-509.json ] && echo "was run: $W/heldout/quoted-509.json" || { one node $W/quote.mjs "$C" $B/walker/soft400; keep "Walker: the quoted practice figure, seed 509, run once on $C" $W/heldout/quoted-509.json; }
say "3. freeze and gate"; [ -e $W/frozen/powered.json ] || { one node $W/freeze.mjs powered | tee $W/freeze-powered.log; [ -e $W/frozen/powered.json ] || { keep "Walker: under the freezing line on $C" $W/frozen/tries.json $W/freeze-powered.log; stop "not frozen"; }; keep "Walker on the powered leg frozen, before its gate" $W/frozen/tries.json $W/frozen/powered.json $W/freeze-powered.log; }
ok=0; one node $W/gate.mjs powered | tee $W/gate-powered.log || ok=1; keep "Walker on the powered leg: its gate, run once" $W/heldout $W/gate-powered.log; [ $ok = 0 ] || stop "the gate is not passed; the number stands"
if [ ! -d $W/frozen/$NAME ]; then mkdir -p $W/frozen/$NAME/check $W/frozen/$NAME/frozen $W/frozen/$NAME/heldout; cp -r $W/src $W/{count,rig,gate,freeze,rehearse}.mjs $W/gate-rules.json $W/examples.json $W/frozen/$NAME/; cp $W/check/rig.mjs $W/frozen/$NAME/check/; cp $W/frozen/powered.json $W/frozen/tries.json $W/frozen/$NAME/frozen/; cp $W/heldout/powered-try*.json $W/frozen/$NAME/heldout/; cp $W/freeze-powered.log $W/frozen/$NAME/freeze.log; cp $W/gate-powered.log $W/frozen/$NAME/gate.log; (cd $W/frozen/$NAME && python3 ../../../v2/slot.py geo node gate.mjs powered again) || stop "the frozen copy does not count the same"; keep "Walker on the powered leg: the frozen copy the page takes" $W/frozen/$NAME; fi
say "4. stairs up as measured motion"; AT=$C one python $W/check/stairs_sums.py > $W/build/stairs-sums.txt; node $W/check/stairs_measured.mjs -w | tail -2; keep "Walker: stairs up on $C" $W/stairs-sums.json $W/stairs.json
say "5. fair counts, stopping, every mistake with its hour and its undoing: on the farm"; rm -rf "./$B"; node $W/train/bundle.mjs - $B 0 400; cp $W/train/look.sh $B/look.sh; J=w-named-$C; [ -e ~/lane/farm/done/$J ] || { node22; farm run "$J" --cpus 60 --hours 3 --send $B $W/farmjobs/node22 --get "$B/walker/out/*.txt" "$B/walker/out/mistakes.json" -- bash -c "cd $B && COUNTED=1 NAME='walk_powered, frozen on $C' sh look.sh"; }; farm wait "$J" | tail -20
O=~/lane/farm/done/$J/$B/walker/out; cp "$O/mistakes.json" $W/mistakes.json; grep -q "all as said" "$O/undone.txt" || stop "undoing a mistake does not turn it round, see $O/undone.txt"; mkdir -p $W/looks; cp "$O"/*.txt $W/looks/; rm -f -- $W/looks/m-*.txt; cp "$O/dies.txt" $W/check/board_dies.log; for k in fair hard; do sed '1s/^COUNTED //' "$O/counted-$k.txt" > $W/heldout/fair-$k-powered.json; done; keep "Walker: what each mistake does, the fair counts, stopping, on $C" $W/mistakes.json $W/looks $W/heldout $W/check/board_dies.log
say "6. motions for the films"; sh $W/train/films.sh; keep "Walker: four motions for the films, on $C" $W/motion
say "done. The prose of README.md and PREDICTION.md (guess against outcome) is still to be written by hand"
