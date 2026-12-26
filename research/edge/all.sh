#!/bin/sh
# The whole experiment on any committed walker, two processes: ./all.sh [commit]   (EVALS, PER, NTRAIN, SEED as environment variables)
set -e; cd "$(dirname "$0")"; C=$(node freeze.mjs "${1:-HEAD}"); node plumbing.mjs "$C"
two() { node run.mjs "$C" "$1" 0 2 & a=$!; node run.mjs "$C" "$1" 1 2; wait $a; }
two gate; two slow
node report.mjs "$C" gate >/dev/null   # stops here if the able walker fails the gate
two able190; node run.mjs "$C" cases; two ceiling; two train; two test; node report.mjs "$C"
