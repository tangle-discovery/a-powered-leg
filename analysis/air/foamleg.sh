#!/bin/bash
# the whole leg's air in OpenFOAM, on the farm, in two jobs:   foamleg.sh cut|solve <folder>
#   cut     the case of every mesh, side by side, few processors          GRIDS, CASE, FREE, CELLS="1 0.75 0.6", DP (Pa, both fans), ROUNDS from outside
#   solve   mesh after mesh, coarse to fine, each begun from the one before, on PROCS processes, each held to a processor of its own (LOOSE=1: not)
D=$2; G=$PWD/$GRIDS; cd "$D" || exit 1; export CLOSED=1 FREE; N=${PROCS:-32}; M=(${CELLS:-1 0.75 0.6}); [ -e $G/ok ] || { echo no grids; exit 1; }; [ -z "$REV" ] || grep -q "$REV" $G/ok || { echo "the grids are not of commit $REV"; exit 1; }; mkdir -p way; ln -sf $G/*.npz way/; T0=$SECONDS; say(){ echo "[$((SECONDS-T0)) s] $*"; }
if [ "$1" = cut ]; then
  for h in "${M[@]}"; do ( python foamleg.py make c$h way $CASE h=$h dp_left=${DP:-150} dp_right=${DP:-150} n=$N end=${ROUNDS:-240} > cut$h.log 2>&1 && cd c$h && foam checkMesh > log.check 2>&1 && touch ok ) & done; wait
  for h in "${M[@]}"; do grep -vE "^   lid|start cells" cut$h.log; grep -E "cells: |regions|Mesh OK|\*\*\*|Failed" c$h/log.check; [ -e c$h/ok ] || { echo "mesh $h: no case"; exit 1; }; done; say cut; exit; fi
# each process gets a processor of its own: two that share one make all others wait at every sum. Done from outside, because `foam` loads its library into whatever it starts, and a shell in between breaks on that
hold(){ python3 - "$PWD" $N <<'PY' &
import os,sys,time
d,n,c,t=os.path.realpath(sys.argv[1]),int(sys.argv[2]),sorted(os.sched_getaffinity(0)),time.time()
while time.time()-t<300:
    p=[]
    for q in filter(str.isdigit,os.listdir("/proc")):
        try:
            if open(f"/proc/{q}/comm").read().strip()=="simpleFoam" and os.path.realpath(os.readlink(f"/proc/{q}/cwd"))==d: p.append(int(q))
        except OSError: pass
    if len(p)>=n: [os.sched_setaffinity(q,{c[i%len(c)]}) for i,q in enumerate(sorted(p))]; print(f"{len(p)} processes held on {len(c)} processors",flush=True); break
    time.sleep(.3)
else: print("NOTE: processes not held, the run may be slow",flush=True); p=[]
import re          # and the run ends itself when it has become pointless: the solver looks for a file named stop after every round
while any(os.path.exists(f"/proc/{q}") for q in p):
    time.sleep(10); t=open(d+"/log",errors="replace").read(); e=[float(x) for x in re.findall(r"sum local = ([\d.e+-]+)",t)]; w=None
    if re.search(r"= -?nan\b",t): w="a value is not a number"
    elif len(e)>60 and min(e[-10:])>20*min(e[20:]): w=f"what enters and leaves the cells grows apart again: {min(e[20:]):.3g}, now {e[-1]:.3g}"
    if w: open(d+"/stop","w").close(); print("ENDED BY ITSELF:",w,flush=True); break
PY
}
P=
for h in "${M[@]}"; do
  [ -e c$h/ok ] || { echo "mesh $h: no case"; exit 1; }; [ -z "$P" ] || python foamleg.py seed c$h $P; cd c$h; sed -i "s/numberOfSubdomains [0-9]*/numberOfSubdomains $N/" system/decomposeParDict; rm -rf processor* stop
  foam decomposePar > log.dec 2>&1 || { tail -20 log.dec; exit 1; }; say "mesh $h cut into $N"
  [ -n "$LOOSE" ] || hold; foam -n $N simpleFoam > log 2>&1 || { grep -vE "addr2line|symbol lookup" log | grep -E "^Time|Solving|continuity|Foam::" | tail -20 | cut -c1-200; exit 1; }; [ -e stop ] && exit 1; say "$(grep Exec log | tail -1)"
  foam reconstructPar -latestTime > log.rec 2>&1 || { tail -5 log.rec; exit 1; }; rm -rf processor*; cd ..
  python foamleg.py read c$h > foam_$h.json || exit 1; cat foam_$h.json; python release.py c$h/field.npz foam_$h.json way $CASE $h > release.log || { tail -5 release.log; exit 1; }; tail -1 release.log > release_$h.json; cat release_$h.json; grep -E "Solving for T" c$h/log | tail -4 | cut -c1-150; P=c$h/field.npz; say "mesh $h done"
done; python lines.py write $P .
