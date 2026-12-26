#!/bin/bash
# all three meshes of the side frames side by side, then one report: bash analysis/leg2/frame_farm.sh (about 48 processors; writes analysis/leg2/frame.json)
export FE_DIR=fe; cd "$(dirname "$0")/../.."; mkdir -p fe;
for m in A B C; do OMP_NUM_THREADS=8 PAR=2 python -u -c "import sys; sys.path.insert(0,'analysis/leg2'); import frame; frame.solve('$m')" > fe/$m.log 2>&1 & done; wait
tail -n 30 fe/?.log; python analysis/leg2/frame.py A B C
