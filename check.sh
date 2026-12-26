#!/bin/bash
# Reruns the headline numbers from source and fails if one has drifted.   ./check.sh [name ...]     JOBS=4 ./check.sh
# LATE means a part ran out of time (LIMIT, 580 seconds) and says nothing either way. Independent parts run side by side; each writes its log to ~/.cache/leg-check/<name>.log
# nets: 'open' means no break or short in what is written, rows may still wait. ways --quick counts sections, NOT leaks; the full line fails until the duct is drawn and replaces it in that commit
cd "$(dirname "$0")"; ROOT=$PWD; . ~/shop/env.sh; export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 ROOT L=${LOGS:-$HOME/.cache/leg-check}; mkdir -p $L; unset LEG_BODY
P='parts|python making/parts.py --check --at HEAD
weights|python analysis/leg2/mass.py --check
sums|for n in touch toes motor drive hungry lighter; do python analysis/leg2/$n.py --check || e=1; done; exit ${e:-0}
order|python making/rebuild.py --read-order
nets|python order/nets.py --gate
circuits|python v2/circuit.py
rooms|python making/rooms.py
threads|python making/thread_wall.py
ways|python analysis/air/ways.py --quick
walker|node walker/test.mjs
machine|node walker/check/machine.mjs
files|python making/check_files.py'
one(){ n=${1%%|*}; c=${1#*|}; a=$(date +%s); timeout ${LIMIT:-580} bash -c "$c" > $L/$n.log 2>&1; e=$?; case $e in 0) r="ok   ";; 124) r="LATE "; e=1; echo "not finished in ${LIMIT:-580} s: no verdict. Try LIMIT=3000 ./check.sh $n" >> $L/$n.log;; *) r="DRIFT"; e=1;; esac; printf '%s %-10s %4d s   %s\n' "$r" $n $(($(date +%s)-a)) "$(tail -n 1 $L/$n.log | cut -c1-110)"; return $e; }; export -f one
if [ $# -gt 0 ]; then P=$(for n in "$@"; do grep "^$n|" <<<"$P"; done); fi
if xargs -d '\n' -P "${JOBS:-4}" -I{} bash -c 'one "$1"' _ {} <<<"$P"; then echo "all headline numbers hold"; else echo "something drifted or did not finish: read the logs in $L"; exit 1; fi
