#!/bin/sh
# ./v2/save.sh <module> "message"   commits one builder's own files and nothing else
cd "$(dirname "$0")/.." || exit 1
case "$1" in battery|boards|loom|kdrive|adrive|frame|covers|knee|socket)      # these carry conductors: no break and no short may go in
  python order/nets.py --gate > /tmp/nets.$$ || { grep -v '^   ' /tmp/nets.$$; echo "not saved: order/nets.py --gate refuses"; rm -f /tmp/nets.$$; exit 1; }; rm -f /tmp/nets.$$;; esac
exec flock ~/v2/git.lock sh -c 'git add "v2/$0.py" "v2/out/$0.json" && git commit -qm "$1" -- "v2/$0.py" "v2/out/$0.json"; git log --oneline -1' "$1" "$2"
