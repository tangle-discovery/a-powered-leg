#!/bin/bash
# Does rebuild.sh notice what it should? A toy repository of twelve one-piece sections, with planted faults. Writes under $TMPDIR and removes it. About a minute.
set -e; R=$(cd "$(dirname "$0")/../.." && pwd); T=$(mktemp -d); trap 'rm -rf "$T"' EXIT; mkdir -p $T/r/{v2/out,v2/mesh,making,order,analysis/leg2}; cd $T/r; git init -q; G="git -c user.name=x -c user.email=x@x"
cp $R/rebuild.sh .; cp $R/making/rebuild.py making/; cp $R/v2/meshes.py $R/v2/slot.py v2/; bad=0; n=0; export SLOT_HELD=1      # a toy: takes no heavy place
box='import os,json,sys,numpy as np
m=os.path.basename(__file__)[:-3]; H=os.path.dirname(os.path.abspath(__file__)); o=os.path.expanduser(os.environ.get("V2_OUT") or "~/v2/out"); os.makedirs(o,exist_ok=True); s=1.
#SIZE
V=np.array([[0,0,0],[s,0,0],[0,1,0],[0,0,1]],"f4"); F=np.array([[0,2,1],[0,1,3],[1,2,3],[0,3,2]],"i4"); np.savez(o+f"/{m}.npz",**{"a:v":V,"a:n":V,"a:f":F}); json.dump(dict(module=m,parts=[dict(id="a",name="a",mat="steel",group="shank",T=[[1,0,0,0,0,1,0,0,0,0,1,0]],vol_mm3=.17)]),open(f"{H}/out/{m}.json","w"))'
for m in socket knee kdrive adrive spring foot battery boards frame ankle covers loom; do echo "$box" > v2/$m.py; V2_OUT=$T/o python v2/$m.py; done; V2_OUT=$T/o python v2/meshes.py pack > /dev/null
echo 'import json,os; json.dump({},open(os.path.dirname(os.path.abspath(__file__))+"/battery_ways.json","w"))' > v2/battery_route.py; echo '{}' > v2/battery_ways.json
$G add -A; $G commit -qm "all right"
sed -i 's/^#SIZE/s=1.5/' v2/knee.py                                                                                   # another shape than the committed one
sed -i 's/^#SIZE/os.path.exists(os.path.expanduser("~\/v2\/kept.brep"))/' v2/socket.py                                 # looks into a drawer of the home folder
sed -i 's/^#SIZE/np.load(H+"\/mesh\/covers.npz")/' v2/covers.py                                                        # reads its own earlier mesh
sed -i 's/^#SIZE/try: np.load(H+"\/mesh\/ankle.npz")\nexcept OSError: pass/' v2/ankle.py                               # the same, and says nothing about it
sed -i 's/^#SIZE/os.path.exists(H+"\/battery_ways.json")/' v2/battery.py                                               # looks whether its ways are there: allowed, but said
echo 'raise SystemExit("no")' >> v2/spring.py; echo 'import os; os.kill(os.getpid(),9)' > v2/foot.py
$G commit -qam faults; ./rebuild.sh $T/f --every -j 2 > $T/said.txt 2>&1 && { echo "WRONG ended with 0"; bad=1; }
t(){ n=$((n+1)); if grep -qE "$1" ${3:-$T/said.txt}; then echo "ok    $2"; else echo "WRONG $2"; bad=$((bad+1)); fi; }
t '^ran +adrive.* 1 the same' "an untouched section comes out as committed"; t '^ran +knee.* 0 the same' "another shape is seen"; t 'a: outer measures differ by 0.50' "and named" $T/f/said/differs.txt
t '^FAILED +spring.*code 1' "a script that fails"; t '^KILLED +foot.*says nothing' "a script that was killed says nothing"; t '^FAILED +covers' "a section that reads its own earlier mesh fails"; t 'EARLIER BUILD: covers: covers.py read v2/mesh/covers.npz' "and the file is named"
t '^FAILED +ankle.* 1 the same' "also when it hides it and the shape is right"; t 'battery: battery.py looked for v2/battery_ways.json; went on without' "a first pass without the earlier ways is allowed and said"; t '^ran +battery.* 1 the same' "and counts as run"
t 'NOT WRITTEN HERE ~/v2/kept.brep' "a drawer in the home folder is listed" $T/f/said/outside.txt; t '^NOT RUN +loom: needs .*covers' "what needs a failed section is not run"; t 'NOT MADE AGAIN' "stored things are named"; t '^NOT THE SAME' "the last line says so"
./rebuild.sh $T/p --past -j 2 > $T/said.txt 2>&1 && { echo "WRONG --past ended with 0"; bad=$((bad+1)); }
t '^LEANS +covers.* 1 the same.*lent to it' "--past: a section that leans on its earlier mesh is lent it, and compared"; t '^KILLED +foot.*STANDS IN' "--past: the committed one stands in for a broken one"; t '^(ran|LEANS) +loom' "--past: what comes after is tried"; t '^NOT THE SAME' "--past is never a pass"
./rebuild.sh $T/s -j 1 > $T/said.txt 2>&1 && { echo "WRONG ended with 0"; bad=$((bad+1)); }; t '^STOPPED  socket|^STOPPED  knee came out different.*Not started: kdrive' "without --every or --past the first break ends the run"; ! grep -qE "^(ran|FAILED) +(adrive|loom|page)" $T/said.txt || { echo "WRONG it went on"; bad=$((bad+1)); }; t '^NOT THE SAME' "and says it is no pass"
./rebuild.sh $T/q --from-solids --every > $T/said.txt 2>&1 && bad=$((bad+1)); t '^TAKEN AS COMMITTED, not drawn again: socket' "--from-solids says what it took"; ! grep -qE "^(ran|FAILED) +(socket|knee|loom) " $T/said.txt && cmp -s $T/q/leg/v2/mesh/knee.npz v2/mesh/knee.npz && [ -e $T/q/home/v2/out/knee.npz ] && [ "$(cat $T/q/said/drawn.json)" = "{}" ] || { echo "WRONG it drew, or lost, or claims to have drawn the solids"; bad=$((bad+1)); }; t '^NOT THE SAME' "and a failed step after them is no pass"
./rebuild.sh $T/f > $T/said.txt 2>&1 && bad=$((bad+1)); t 'not empty' "a folder with something in it is refused"
[ -z "$(git status --porcelain)" ] && echo "ok    the repository it was started from is untouched" || { echo "WRONG it changed its own repository"; bad=$((bad+1)); }
echo "$((n+1)) cases, $bad wrong"; [ $bad = 0 ]
