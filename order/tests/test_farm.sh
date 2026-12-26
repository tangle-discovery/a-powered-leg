#!/bin/sh
# Does order/farm.sh notice files that are not the ones that were sent? A stand-in for the farm runs the job here, with a stand-in for the prover,
# and spoils one thing on the way. Takes a minute; sends nothing.  sh order/tests/test_farm.sh
HERE=$(cd "$(dirname "$0")/.." && pwd); T=$(mktemp -d); trap 'rm -rf "$T"' EXIT; mkdir -p "$T/shop/bin" "$T/py" "$T/lane/farm/done" "$T/r/order" "$T/r/v2/out" "$T/out"; wrong=0
cp "$HERE/farm.sh" "$HERE/prove.py" "$HERE/finer.py" "$T/r/order/"; echo '{"steps":[]}' > "$T/r/order/t.json"; echo '{"parts":[]}' > "$T/r/v2/out/t.json"; echo solid > "$T/out/t.npz"; touch -d '1 hour ago' "$T"/r/order/* "$T"/r/v2/out/* "$T"/out/*
cat > "$T/py/python" <<'P'
#!/bin/sh
while [ $# -gt 0 ]; do [ "$1" = --json ] && J=$2; shift; done; echo '{}' > "$J"; [ "$CASE" = "changed while it ran" ] && echo other > mesh/t.npz; echo PROVEN
P
cat > "$T/shop/bin/farm" <<'P'
#!/bin/sh
W=$HOME/there; D=$HOME/lane/farm/done
case $1 in run) N=$2; mkdir -p "$W" "$D/$N"; cp -r "$N" "$W/"
    case $CASE in "changed on the way") echo other > "$W/$N/mesh/t.npz";; "record changed on the way") echo '{}' > "$W/$N/order/t.json";; "lost on the way") rm "$W/$N/mesh/t.npz";; "a stranger beside them") echo x > "$W/$N/order/u.json";; esac
    (cd "$W" && PATH=$HOME/py:$PATH sh "$N/go.sh" > "$D/$N/log.txt" 2>&1; echo $? > "$D/$N/exit"); mkdir -p "$D/$N/$N"; cp -r "$W/$N/said" "$D/$N/$N/"; [ "$CASE" = "answer changed on the way back" ] && echo PROVEN >> "$D/$N/$N/said/steps.txt"; [ "$CASE" = "seal lost" ] && rm -f "$D/$N/$N/said/judged.sha";; wait) cat "$D/$2/log.txt";; esac; exit 0
P
chmod +x "$T/py/python" "$T/shop/bin/farm"
for c in sound "changed on the way" "record changed on the way" "lost on the way" "a stranger beside them" "changed while it ran" "answer changed on the way back" "seal lost"; do
    o=$(CASE=$c HOME=$T V2_OUT=$T/out ROOM=0 CPUS=2 sh "$T/r/order/farm.sh" --only steps t 2>&1); k=$?; sleep 1
    if [ "$c" = sound ]; then [ $k = 0 ] && echo "$o" | grep -q "^sealed: " && echo "$o" | grep -q "^PROVEN"; else [ $k != 0 ] && echo "$o" | grep -q "no answer: " && ! echo "$o" | grep -q "^PROVEN"; fi && echo "ok   $c: $(echo "$o" | grep -m1 "no answer\|^sealed")" || { echo "FAIL $c"; echo "$o" | tail -12; wrong=1; }
done
# the whole proof as three jobs, and its record: a stand-in for the prover that prints and writes what the true one does, in short
cp "$HERE/record.py" "$T/r/order/"; mkdir -p "$T/r/v2/mesh" "$T/r/analysis"; cp "$T/out/t.npz" "$T/r/v2/mesh/"; echo x > "$T/r/analysis/x"; printf '# how\n\n<!-- results -->\nold\n' > "$T/r/order/PROOF.md"; rm -f "$T/r/v2/__pycache__"; cd "$T/r"; git init -q; g() { git -c user.name=x -c user.email=x@users.noreply.invalid "$@"; }; g add -A; g commit -qm x
cat > "$T/py/python" <<'P'
#!/usr/bin/env python3
import sys,json,os
a=sys.argv; w="steps" if "--steps" in a else "bend" if "--moving" in a else "loose"; no=w==os.environ.get("REFUSE"); part=os.environ.get("CASE")=="only a section"
json.dump(dict(program="p",proven=None if w=="loose" else not no,quick=None,modules=["t"] if part else "all",missing_sections=[],open_points=[],steps=dict(whole_leg=True,equals_v2_out=True,sections={"t":{}},refusals=[dict(section="t",step="t.1",sort="blocked",text="in the way")]*no) if w=="steps" else None,bend=dict(clashes=[dict(a="t/a",b="t/b",mm3=9,joint="knee",at="3",times=1,x=1)]*no) if w=="bend" else None),open(a[a.index("--json")+1],"w"))
print({"steps":"moves by section  proven\nt  1\nall  1\n"+"finished leg: 1 pieces\n"*(not part)+"NOT JUDGED, only a reason: 1 moves\n  t.2: laid, t/a: it is paint\n9 looks asked","bend":"Bending, knee 0 to 113","loose":"FREE TO MOVE 1 mm: 0"}[w]); print("no verdict asked for" if w=="loose" else "NOT PROVEN" if no else "PROVEN, for the moves the solids can judge"); sys.exit(no)
P
r() { n=$((n+1)); if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; echo "$o" | tail -8; wrong=1; fi; }; n=8; run() { o=$(CASE=$1 REFUSE=$2 HOME=$T ROOM=0 CPUS_APART=2 "$T/r/order/farm.sh" --apart --committed 2>&1); k=$?; R=$(echo "$o" | sed -n 's/^write it down with: order.farm.sh --record //p'); sleep 1; }; rec() { o=$("$T/r/order/farm.sh" --record $R 2>&1); k=$?; }
run "" ""; r "three jobs side by side end with 0" '[ $k = 0 ] && [ $(echo $R | wc -w) = 3 ]'; rec; r "and are written down as proven, with their commit and what was not judged" '[ $k = 0 ] && grep -q "\"proven\": true" order/proof.json && grep -q "\"commit\": \"$(git rev-parse --short HEAD)\"" order/proof.json && grep -q "it is paint" order/PROOF.md && ! grep -q "^old" order/PROOF.md'; A=$R
R=$(echo $A | cut -d" " -f1,2); rec; r "a missing part: nothing written" '[ $k != 0 ] && echo "$o" | grep -q "NOTHING WRITTEN: missing"'
f=$(echo $A | cut -d" " -f1); cp "$f/steps.txt" "$T/keep"; echo PROVEN >> "$f/steps.txt"; R=$A; rec; r "an answer changed afterwards: nothing written" '[ $k != 0 ] && echo "$o" | grep -q "not as the job wrote it"'; cat "$T/keep" > "$f/steps.txt"
echo y > analysis/x; g commit -qam y; run "" bend; r "one part refuses: the three end with 1" '[ $k = 1 ]'; B=$R; rec; r "and are written down as not proven, with the strike" '[ $k = 0 ] && grep -q "\"proven\": false" order/proof.json && grep -q "9 mm3 at knee 3: t/a | t/b" order/PROOF.md'
R="$(echo $A | cut -d" " -f1,2) $(echo $B | cut -d" " -f3)"; rec; r "parts of two commits: nothing written" '[ $k != 0 ] && echo "$o" | grep -q "different commits"'
run "only a section" ""; rec; r "a run of only some sections: nothing written" '[ $k != 0 ] && echo "$o" | grep -q "NOTHING WRITTEN"'
cp order/proof.json order/PROOF.md "$T/"; o=$("$T/r/order/farm.sh" --record --try $R 2>&1); k=$?; r "with --try it is read to the end, and still nothing written" '[ $k = 0 ] && echo "$o" | grep -q "^A TRY, nothing written" && cmp -s order/proof.json "$T/proof.json" && cmp -s order/PROOF.md "$T/PROOF.md"'
o=$(HOME=$T V2_OUT=$T/out ROOM=0 "$T/r/order/farm.sh" 2>&1); k=$?; r "the whole leg as it lies there, from no commit: not sent" '[ $k = 2 ] && echo "$o" | grep -q "judged from a commit"'
printf 'import helper\n' > v2/t.py; printf 'x=1\n' > "$T/helper.py"; mkdir -p analysis/leg2; cp "$T/helper.py" analysis/leg2/; g add -A; g commit -qm z; run "" ""; r "a script a drawing takes in from analysis/leg2 is sent with it" '[ $k = 0 ] && for q in $R; do [ -e "$q/frozen/analysis/leg2/helper.py" ] || exit 1; done'
echo "$n cases, $([ $wrong = 0 ] && echo 0 wrong || echo SOME WRONG)"; exit $wrong
