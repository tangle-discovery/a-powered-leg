#!/bin/sh
# Makes the pictures in renders/ from one commit:   renders/make.sh [draft|final] [name ...]      names: hero leg open apart (all four without a name)
# final: 3840 wide, on the farm's graphics cards (renders/farm.sh), one card each. draft: 1000 wide on this computer without a card, about 2 minutes each on a free box of 8 processors.
# Drawn is COMMIT (default: the last one), from a clean copy of it, never the folder as it lies. renders/full/ gets the picture as drawn, renders/ a small one for the page. The commit's number is written into each file (a JPEG comment: `file renders/hero.jpg` shows it) and into renders/pictures.json.
# WIDE, SAMPLES: other sizes. GPUS: fewer cards than pictures. PERSON_DIR: the folder with the person's solved cloth (default ~/person_out), the hero needs it. Copies and raw pictures go to $PICTURES (default ~/pictures).
set -e
cd "$(dirname "$0")/.."; R=$PWD; kind=${1:-draft}; [ $# -gt 0 ] && shift; [ $# -gt 0 ] || set -- hero leg open apart
case $kind in draft) w=${WIDE:-1000}; n=${SAMPLES:-48};; final) w=${WIDE:-3840}; n=${SAMPLES:-512};; *) sed -n 2,5p "$0"; exit 1;; esac
shots=""; for p in "$@"; do case $p in hero) s=stride;; leg) s=hero;; open) s=cutaway;; apart) s=exploded;; *) echo "no picture called $p"; exit 1;; esac; shots="$shots${shots:+,}$s"; done
C=$(git rev-parse --short "${COMMIT:-HEAD}^{commit}"); base=${PICTURES:-$HOME/pictures}; mkdir -p "$base"; o=$(mktemp -d "$base/make-$C.XXXXXX"); D=$o/clean; M=$o/solids
git clone -q --shared . "$D"; git -C "$D" checkout -q "$C"; cd "$D"; V2_OUT=$M python v2/meshes.py unpack > "$o/unpack.txt"; export V2_OUT="$M"
if [ "$kind" = final ]; then j=$(basename "$o" | tr . -)      # 0069: the hero's moment in the solved cloth of the walk (stride0.0147 in v2/shoot.py)
  case ,$shots, in *,stride,*) FILM=${FILM:-walk}; FRAME=${FRAME:-0069}; export FILM FRAME;; esac; PICTURES=$o LINK=1 JPG=1 KEEP=${KEEP:-6} GPUS=${GPUS:-$#} renders/farm.sh "$j" "$shots" "$w" "$n"; run=$o/$j
else
  python v2/shoot.py checkpose; run=$o; python renders/stamp.py see "$M" v2/out "$o"      # the drives stay on their pins, or no picture; which leg this is, read off the solids
  python v2/slot.py render blender -b --python-exit-code 1 -P v2/shoot.py -- "$shots" "$o" "$w" "$n" 110 > "$o/log.txt" 2>&1 || { r=$?; grep -a "rror" "$o/log.txt" | tail -5; [ $r = 137 ] || [ $r = 247 ] && echo "Blender was stopped from outside, most likely for want of memory (it needs about 3 GB)"; echo "no picture made, code $r, log: $o/log.txt"; exit 1; }
  for s in $(echo "$shots" | tr , ' '); do python v2/shoot.py post "$o/$s.png" "$o/$s.jpg"; python renders/stamp.py drawn "$o" "$o/$s.jpg"; done
fi
cd "$R"; for p in "$@"; do case $p in hero) s=stride;; leg) s=hero;; open) s=cutaway;; apart) s=exploded;; esac; python renders/stamp.py keep "$run/$s.jpg" "$p.jpg"; done
rm -rf "$D" "$M"; rm -f "$o"/*.png
