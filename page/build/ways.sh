#!/bin/sh
# Works out the ways on the farm (40 processors) and leaves the answers in page/.cache, where page/build.mjs finds them.   page/build/ways.sh
# It sends lists, meshes, records and the two programs, all frozen together; nothing else.
set -e; AT=${AT:-HEAD}
. "$HOME/shop/env.sh"; export PATH="$HOME/shop/bin:$PATH"; ROOT=$(cd "$(dirname "$0")/../.." && pwd); W=$(mktemp -d); N=page-ways-$(date +%H%M%S); cd "$ROOT"; C=${CPUS:-40}
MAIN=order/main.json; git cat-file -e "$AT:$MAIN" 2>/dev/null || MAIN=order/main.draft.json
mkdir -p "$W/v2" "$W/order" "$W/page/build" "$W/o" page/.cache; git archive "$AT" v2/out v2/mesh v2/layout.py order | tar x -C "$W"; cp page/build/ways.py "$W/page/build/"; [ -f page/.cache/ways.cache ] && cp page/.cache/ways.cache "$W/o/"
(cd "$W"; farm run "$N" --cpus "$C" --hours 1 --send v2 order page o --get 'o/*' -- sh -c "python -u page/build/ways.py o/ways.json -j $C --main $MAIN --cache o/ways.cache"); farm wait "$N" | tail -14; python -c 'import pickle,sys,os; a,b=sys.argv[1:]; d=pickle.load(open(a,"rb")) if os.path.exists(a) else {}; d.update(pickle.load(open(b,"rb"))); pickle.dump(d,open(a+".new","wb")); os.replace(a+".new",a)' page/.cache/ways.cache "$HOME/lane/farm/done/$N/o/ways.cache"; rm -r "$W"
