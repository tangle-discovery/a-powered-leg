#!/bin/sh
# v2/peek.sh modules out.png [side|left|front|back|quarter|top|under|cut] [cx,cy,cz,size]   (mm). HIDE=id,id leaves parts out; PX=700; modules may be "all"
# This box is short of memory: previews no longer start the renderer. Real pictures are the picture-maker's (python v2/slot.py render ...).
. ~/shop/env.sh; m=$1; o=$2; v=${3:-quarter}; c=${4:-0,0,330,640}; k=no; [ "$v" = cut ] && v=side && k=y
[ "$m" = all ] && m=$(ls ~/v2/out | grep -v tmp | sed 's/.npz//' | tr '\n' ' ') || m=$(echo "$m" | tr ',' ' ')
exec nice -n 5 python "$(dirname "$0")/quick.py" "$o" "$v" "$c" $k $m
