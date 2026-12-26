#!/bin/sh
# Proves the leg on the shared machine, with nobody's queue in the way.
#
#   order/farm.sh --committed             the whole leg: steps, bend check and loose pieces, side by side. The whole leg is judged from a commit only: shapes that still move would waste it
#   order/farm.sh knee socket             only these sections, as they lie here now
#   order/farm.sh --main FILE knee ..     with FILE as the order of the main bench (default order/main.json, if there is one)
#   order/farm.sh --only steps ..         one of: steps, bend, loose; or "steps loose"
#   order/farm.sh --committed knee ..     the last commit, with the meshes in it, instead of the files as they lie here now
#   COMMIT=abc123 order/farm.sh --committed ..   that commit instead of the last one, judged by the last commit's prove.py
#   order/farm.sh --quick --committed     the quick form for owners: says what changed since the last run of a commit (whole, or of the same sections), takes over from it
#                                         every answer about pieces that are the same, and judges the rest. No proof: the whole run is
#   order/farm.sh --read FOLDER           reads the answers in FOLDER once more; with --only before it, these parts
#   order/farm.sh --apart --committed     the whole proof as three jobs side by side, one for each part, each with CPUS_APART processors of its own (default 48): the quickest form; same questions, same seal
#   order/farm.sh --record RUN [RUN ..]   writes order/proof.json and the end of order/PROOF.md from the sealed run or runs of one commit that hold all three parts
#   order/farm.sh --record --try RUN ..   only says whether it could, also for runs of some sections. First the small one to its end, then the whole: --apart --committed knee, then this
#   CPUS=16 order/farm.sh                 other than 40 processors
#
# It freezes records, lists and meshes together first (and starts again if a build writes one of them meanwhile), sends only design files,
# waits, and leaves in ~/v2/farm/<name>/: steps.txt bend.txt loose.txt and the same as .json; and frozen/, exactly what was judged.
# Every line is in the job's log while it runs: farm log <name>.
# Each run has a folder of its own there, named by time and process, with solids, lists, records and programs in it; nothing in it is shared.
# Every file is sealed by its hash before it is sent: the job does not start if one arrived otherwise or a stranger lies beside them, and
# hashes them all again at its end, with the answers. If anything differs, there is no answer. sent.sha, judged.sha, results.sha hold the hashes.
# What it freezes lies once in ~/v2/farm/store, by its hash; the runs' folders hold links to it, so an unchanged mesh is not written again.
# A run adds 1 to 5 MB here: its texts and answers; new meshes come on top, once. It does not start with less than 6.5 GB free (ROOM=.. MB).
# Ends with 0 only if everything asked for is proven.
set -e
HERE=$(cd "$(dirname "$0")" && pwd); ROOT=$(dirname "$HERE"); REPO=$ROOT; MESH=${V2_OUT:-$HOME/v2/out}; CPUS=${CPUS:-40}; MAIN=; GIT=; READ=; QUICK=; APART=; ONLY="steps bend loose"
while :; do case "$1" in --main) MAIN=$(realpath "$2"); shift 2;; --only) ONLY=$2; shift 2;; --committed) GIT=1; shift;; --quick) QUICK=1; shift;; --apart) APART=1; shift;; --record) shift; exec python3 "$HERE/record.py" "$@";; --read) READ=$2; shift 2;; -*) sed -n '2,26p' "$0"; exit 2;; *) break;; esac; done
# a part counts only if it ended by itself (0 or 1), with a verdict as its last line, and left a whole json: a killed one says "no answer"
# sealed: judged were the very files that were sent, and the answers are those the job wrote
sealed() { [ -e "$1/sent.sha" ] || { echo "an older run: nobody compared what was judged with what was sent"; return 0; }
    [ -s "$1/sent.sha" ] && cmp -s "$1/sent.sha" "$1/judged.sha" || { echo "no answer: what was judged is not what was sent"; head -5 "$1/arrived.txt" 2>/dev/null; return 1; }
    for w in $ONLY; do for q in txt json code; do h=$(sha256sum < "$1/$w.$q" 2>/dev/null | cut -d' ' -f1); [ -n "$h" ] && grep -q "^$h  $w.$q\$" "$1/results.sha" 2>/dev/null || { echo "no answer: $w.$q is not as the job wrote it"; return 1; }; done; done
    echo "sealed: $(wc -l < "$1/sent.sha") files judged as they were sent"; }
read_() { sealed "$1" || return 1; bad=0; for w in $ONLY; do c=$(cat "$1/$w.code" 2>/dev/null || true); l=$(tail -1 "$1/$w.txt" 2>/dev/null || true); echo "== $w"
    case "$c:$l" in 0:PROVEN*|1:"NOT PROVEN"*|0:"QUICK FORM, no proof: nothing refused"|1:"QUICK FORM, no proof: REFUSED"*|[01]:"no verdict asked for") python3 -c 'import json,sys; json.load(open(sys.argv[1]))' "$1/$w.json" 2>/dev/null || { echo "no answer: its json is missing or broken"; bad=1; continue; };; *) echo "no answer: ended ${c:-without a code}${l:+, last line: $l}"; bad=1; continue;; esac
    echo "$l"; [ "$w" = loose ] || [ "$c" = 0 ] || bad=1; done; echo "text and json in $1"; return $bad; }
if [ -n "$READ" ]; then read_ "$READ"; exit; fi
if [ -n "$APART" ]; then
  [ -n "$GIT" ] && [ -z "$QUICK" ] || { echo "--apart is for a commit (--committed), and not for the quick form"; exit 2; }; COMMIT=$(git -C "$ROOT" rev-parse --short "${COMMIT:-HEAD}"); export COMMIT; T=$(mktemp -d); trap 'rm -rf "$T"' EXIT; P=
  for w in $ONLY; do CPUS=${CPUS_APART:-48} "$0" ${MAIN:+--main "$MAIN"} --committed --only $w "$@" > "$T/$w" 2>&1 & P="$P $!"; done; bad=0; for q in $P; do wait $q || bad=1; done
  for w in $ONLY; do sed "s/^/$w: /" "$T/$w"; done; echo "write it down with: order/farm.sh --record $(cat "$T"/* | sed -n 's/^text and json in //p' | sort -u | tr '\n' ' ')"; exit $bad
fi
[ -n "$*$GIT" ] || { echo "the whole leg is judged from a commit: --committed (sections by name may be judged as they lie here)"; exit 2; }
F=$(df -Pm "$HOME" | awk 'NR==2{print $4}'); [ "$F" -ge "${ROOM:-6500}" ] || { echo "only $F MB free on this computer, ${ROOM:-6500} must be: nothing sent"; exit 2; }      # a run writes up to 0.2 GB here while it is packed, and keeps 1 to 5 MB
MODS="$*"; export PATH="$HOME/shop/bin:$PATH"; N=prove-$(date +%H%M%S)-$$; B=$HOME/v2/farm/$N; D=$B/$N; mkdir -p "$D"
export STORE=$HOME/v2/farm/store; mkdir -p "$STORE"
cat > "$B/once.py" <<'P'
import os,hashlib,sys,tarfile
S=os.environ["STORE"]
def put(b,to):
    """bytes b as the file to: a link to the one copy in the store, written only if it is not there or no longer whole"""
    h=hashlib.sha256(b).hexdigest(); p=f"{S}/{h[:2]}/{h}"; os.makedirs(os.path.dirname(p),exist_ok=True); os.makedirs(os.path.dirname(to) or ".",exist_ok=True)
    if not os.path.exists(p) or hashlib.sha256(open(p,"rb").read()).hexdigest()!=h: t=f"{p}.{os.getpid()}"; open(t,"wb").write(b); os.replace(t,p)
    if os.path.exists(to): os.remove(to)
    os.link(p,to)
if __name__=="__main__":
    T=tarfile.open(fileobj=sys.stdin.buffer,mode="r|")
    for m in T:
        if m.isfile(): put(T.extractfile(m).read(),sys.argv[1]+"/"+m.name)
P
if [ -n "$GIT" ]; then
  mkdir "$B/src"; git -C "$ROOT" archive "${COMMIT:-HEAD}" order v2 analysis | python3 "$B/once.py" "$B/src"; [ -z "$COMMIT" ] || git -C "$ROOT" archive HEAD order/prove.py order/finer.py | python3 "$B/once.py" "$B/src"; echo "commit $(git -C "$ROOT" rev-parse --short "${COMMIT:-HEAD}")"; case "$MAIN" in "$ROOT"/*) MAIN=$B/src/${MAIN#"$ROOT"/};; esac; git -C "$ROOT" rev-parse --short "${COMMIT:-HEAD}" > "$B/commit"; ROOT=$B/src; MESH=$B/src/v2/mesh;
fi
GIT=$GIT PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$B" python3 - "$ROOT" "$MESH" "$D" "$MAIN" <<'P'
import sys,os,shutil,glob,json,time
from once import put
root,mesh,D,main=sys.argv[1:]; ok=False
for n in range(20):                                                       # until no file changed while it was copied, nor in the 5 s before
    shutil.rmtree(D); F=[(f,"order/"+os.path.basename(f)) for f in glob.glob(root+"/order/*.json") if not os.path.basename(f).startswith(("main.","mistakes","proof."))]+[(root+"/order/prove.py","order/prove.py"),(root+"/order/finer.py","order/finer.py")]+[(p+"/"+q,os.path.relpath(p+"/"+q,root)) for p,ds,fs in os.walk(root+"/v2") if not {"mesh","field","__pycache__","out"}&set(os.path.relpath(p,root).split("/")) for q in fs]
    m=main or root+"/order/main.json"; F+=[(m,"order/main.json")] if os.path.exists(m) else []; F+=[(f,"v2/out/"+os.path.basename(f)) for f in glob.glob(root+"/v2/out/*.json")]+[(f,"mesh/"+os.path.relpath(f,mesh)) for f in glob.glob(mesh+"/*.npz")+glob.glob(mesh+"/finer/*.npz")]
    sys.path.insert(0,root+"/order"); import finer; F+=[(root+"/"+q,q) for q in sorted({q for f in glob.glob(root+"/v2/out/*.json") for q in finer.beside(root,os.path.basename(f)[:-5])})]      # what a drawing script takes in from analysis/leg2: the bend check draws light rubs again, finer
    def named(x):                                                         # shape files that a declared motion names, relative to the repository
        if isinstance(x,dict): [named(v) for v in x.values()]
        elif isinstance(x,str) and x.endswith(".npz") and not x.startswith("/") and ".." not in x and os.path.exists(root+"/"+x): F.append((root+"/"+x,x))
    try:
        for f,_ in list(F):
            if f.endswith(".json") and ("/order/" in f or "/v2/out/" in f): d=json.load(open(f)); named({k:d.get(k) for k in("motion","motions")})
        stat=lambda:{f:(os.stat(f).st_mtime_ns,os.stat(f).st_size) for f,_ in F}; a=stat()
        for f,t in F: put(open(f,"rb").read(),D+"/"+t)
        ok=stat()==a and time.time()-max(q[0] for f,q in a.items() if f.endswith((".json",".npz")))/1e9>(5 if not os.environ.get("GIT") else -1e9)
    except (OSError,ValueError) as e: print("not yet:",e)
    if ok: break
    time.sleep(6)
if not ok: sys.exit("a build kept writing for two minutes; nothing sent")
print(f"frozen: {len(F)} files, {sum(os.path.getsize(D+'/'+t) for _,t in F)/1e6:.0f} MB")
P
CARRIED=
if [ -n "$QUICK" ]; then
  # the newest sealed run of a commit, by this very program, that ended with a verdict in every part asked for and kept its answers
  for b in $(ls -dt "$HOME"/v2/farm/prove-*/); do b=${b%/}; [ -s "$b/commit" ] && [ -s "$b/sent.sha" ] && [ -e "$b/mods" ] && { [ ! -s "$b/mods" ] || [ "$(cat "$b/mods")" = "$MODS" ]; } && cmp -s "$b/frozen/order/prove.py" "$D/order/prove.py" || continue; k=1; for w in $ONLY; do [ -s "$b/$w.cache" ] || k=; done; [ -n "$k" ] && (read_ "$b" >/dev/null 2>&1 || ! read_ "$b" 2>/dev/null | grep -q "no answer") && { BASE=$b; break; }; done
  [ -n "$BASE" ] || { echo "no run of a commit, whole or of these sections, by this version of order/prove.py to take answers from; the quick form needs one"; rm -r "$B"; exit 2; }
  CARRY="commit $(cat "$BASE/commit")"; CARRIED="--carried '$CARRY'"; mkdir -p "$D/said"; for w in $ONLY; do cp "$BASE/$w.cache" "$D/said/"; done; python3 "$HERE/changed.py" "$BASE/frozen" "$D" "$CARRY" | tee "$B/changed.txt"
elif [ -n "$GIT" ]; then printf %s "$MODS" > "$B/mods"; fi
cat > "$D/go.sh" <<G
cd "\$(dirname "\$0")" || exit 9; mkdir -p said
{ sha256sum -c --quiet sent.sha; [ ! -e cache.sha ] || sha256sum -c --quiet cache.sha; find . -type f ! -path './said/*' ! -name sent.sha | sort > said/there; sed 's/^[0-9a-f]*  //' sent.sha | sort | comm -13 - said/there | sed 's/^/not sent, but there: /'; } > said/arrived.txt 2>&1
rm -f said/there; [ -s said/arrived.txt ] && { echo "NOT STARTED: the files here are not the ones that were sent"; head -20 said/arrived.txt; exit 9; }
c=$CPUS; export SLOT_HELD=1; date +%T      # nobody to queue behind here
one() { w=\$1; j=\$2; shift 2; s=\$(date +%s); { python -u order/prove.py $MODS "\$@" -v -j \$j --mesh mesh --cache said/\$w.cache --json said/\$w.json $CARRIED 2>&1; echo \$? > said/\$w.code; } | tee said/\$w.txt | sed -u "s/^/\$w: /"; echo "\$w: ended \$(cat said/\$w.code), \$((\$(date +%s)-s)) s"; }
$(case " $ONLY " in " steps bend loose ") echo 'one steps $((c*3/4)) --steps & one bend $((c*3/4)) --moving --finer & one loose $((c/4)) --loose & wait';; " steps loose ") echo 'one steps $((c*2/3)) --steps & one loose $((c/3)) --loose & wait';; " steps ") echo 'one steps $c --steps';; " bend ") echo 'one bend $c --moving --finer';; " loose ") echo 'one loose $c --loose';; *) echo "echo 'no such part: $ONLY'";; esac)
rm -f said/*.lock said/*.tmp
sed 's/^[0-9a-f]*  //' sent.sha | while read -r q; do sha256sum "\$q"; done > said/judged.sha 2>&1; cd said; sha256sum *.txt *.json *.code > results.sha 2>/dev/null
G
[ -z "$QUICK" ] || (cd "$D" && sha256sum said/*.cache > cache.sha)      # the answers carried over, as they set out; the job adds to them
(cd "$D" && find . -type f ! -path './said/*' ! -name sent.sha -print | LC_ALL=C sort | while read -r q; do sha256sum "$q"; done) > "$B/sent.sha"; cp "$B/sent.sha" "$D/sent.sha"
cd "$B"; farm run "$N" --cpus "$CPUS" --hours "${HOURS:-2}" --send "$N" --get "$N/said/*" -- sh -c "sh $N/go.sh; k=\$?; rm -rf $N/mesh $N/v2 $N/order; exit \$k"      # the answers stay there, what was sent goes
farm wait "$N" > "$B/wait.txt" 2>&1 || true
S=$(find "$HOME/lane/farm/done/$N" -type d -name said | head -1); [ -n "$S" ] && { ln -f "$S"/* "$B/" 2>/dev/null || cp "$S"/* "$B/"; }; mv "$D" "$B/frozen"
grep -h "ended [0-9]*, " "$B/wait.txt" || cat "$B/wait.txt"; k=0; read_ "$B" || k=$?
[ -s "$B/commit" ] && { L=$(git -C "$REPO" diff --name-only "$(cat "$B/commit")" HEAD -- v2/out v2/mesh v2/layout.py order/'*.json' ":!order/proof.json" 2>/dev/null | tr "\n" " "); [ -z "$L" ] || echo "changed in a commit since this run began: $L"; }; exit $k
