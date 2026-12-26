#!/bin/sh
# The second question on any committed walker, as it was run on 8f061c8 (README-2.md): ./all2.sh [commit]. Two processes; hours on a busy machine
set -e; cd "$(dirname "$0")"; C=$(node freeze.mjs "${1:-HEAD}"); node plumbing.mjs "$C"; export SOFT=1 TAG=-soft; mkdir -p "runs/$C$TAG"
two() { node fall.mjs "$C" "$1" 0 2 & a=$!; node fall.mjs "$C" "$1" 1 2; wait $a; }
two gate2; node report2.mjs "$C"; export ONLY=backward
two gather; node fall.mjs "$C" learn; two falls; two slips; HOLD=0.3 two slips; NSAVE=24 two savable; two last; two why; node report2.mjs "$C"
CASE=$(node pick2.mjs "$C") WHEN=past SHOW=now,lock,yield120,free node fall.mjs "$C" poses2; node draw2.mjs
