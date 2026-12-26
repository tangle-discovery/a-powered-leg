#!/bin/bash
# mouths.sh <work folder> name:key=value,... ...   several cases of mouth.sh, AIR_JOBS at once
H=$(cd "$(dirname "$0")" && pwd); W=$1; shift; mkdir -p "$W"; export H W
printf '%s\n' "$@" | xargs -P ${AIR_JOBS:-1} -I{} bash -c 'c={}; bash "$H/mouth.sh" "$W/${c%%:*}" $(echo "${c#*:}" | tr , " ") 2>&1 | grep -v "^gas\|^lid\|flow check: good" | sed "s/^/${c%%:*}: /"'
