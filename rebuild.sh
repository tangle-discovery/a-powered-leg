#!/bin/bash
# One command that makes the leg again from its sources, in a new empty folder, and says what differs from what is committed.
#
#   ./rebuild.sh FOLDER                solids, packed meshes, parts list with weights, order, circuits and nets, diagrams, page, checks
#   ./rebuild.sh FOLDER --long         also what takes a farm or hours: the whole proof of the order, the sums of strength, heat and evening, the pictures
#                                      starts nothing more after the first break: it could not end with 0 any more. --every: goes on with what does not need the broken step
#   ./rebuild.sh FOLDER --from-solids  the short form: takes the solids as they are committed and makes everything after them; its last line says so
#   ./rebuild.sh FOLDER --past         goes on past a broken step with its committed product in its place: finds all breaks at once, is never a pass
#   ./rebuild.sh FOLDER --only a,b     only these steps, in a FOLDER where the steps before them have run     --list   names the steps
#   ./rebuild.sh FOLDER --at COMMIT    another commit than the last one     -j 2   how many solids at once (each up to 3 GB and one processor)
#
# It clones this repository into FOLDER/leg and works only there, with a home folder of its own (FOLDER/home), so nothing kept from earlier
# runs on this computer is used; every file it asks for outside those two is listed. It never touches the folder it is started from.
# What it does not make again it takes from the commit, and its last lines name each such thing with the commit it comes from.
# FOLDER/said/ holds the log of every step, what differs (differs.txt), what was read outside (outside.txt) and the summary (summary.txt).
# Ends with 0 only if every step ran, every check held and nothing differs. Nothing here has been built: it is a drawing.
set -e; cd "$(dirname "$0")"
case "${1:-}" in ""|-h|--help) sed -n '2,18p' "$0"; exit 2;; esac
C=$HOME/shop/mamba/envs/cad/bin; [ -x "$C/python" ] && [ -x "$C/node" ] && { [ -x /nix/profile/bin/chromium ] || [ -x "$HOME/shop/browser/chromium" ]; } || ./setup.sh      # gets what is missing, once
. "$HOME/shop/env.sh"; for t in python node npm git; do command -v $t > /dev/null || { echo "there is no $t: nothing started"; exit 2; }; done; exec python making/rebuild.py "$@"
