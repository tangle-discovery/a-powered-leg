#!/bin/bash
# Gets every tool the scripts use, into ~/shop, without touching the rest of your computer. Linux, about 6 GB, about 15 minutes on a good line.
#   ./setup.sh          CAD, both strength codes, the page and a browser to test it in
#   ./setup.sh figure   also Blender 4.2, only needed to redraw the person
# Not here, because only the rented farm has them: warp and xlb (air: analysis/air/net.py, card.py) and OpenFOAM 2412.
# Nothing is installed twice. Delete ~/shop to undo it.
set -e; S=$HOME/shop; mkdir -p $S/bin; export MAMBA_ROOT_PREFIX=$S/mamba
if [ ! -x $S/bin/micromamba ]; then curl -fL https://github.com/mamba-org/micromamba-releases/releases/download/2.0.5-0/micromamba-linux-64 -o $S/bin/micromamba; chmod +x $S/bin/micromamba; fi
M=$S/bin/micromamba
T=$(cd "$(dirname "$0")" && pwd)/making/tools      # every package at the version and build this leg was drawn with
whole() { [ "$(ls $S/mamba/envs/$1/conda-meta/*.json 2>/dev/null | wc -l)" -ge "$(grep -c '^http' $T/$1.txt)" ]; }      # every package on the list is in; one that broke off half way is not
env_() { for k in 1 2 3; do whole $1 && return 0; [ $k = 1 ] || echo "environment $1 is not whole, once more"; if [ -d $S/mamba/envs/$1/conda-meta ]; then $M install -y -n $1 -f $T/$1.txt || true; else rm -rf $S/mamba/envs/$1; $M create -y -n $1 -f $T/$1.txt || true; fi; done; whole $1 || { echo "the environment $1 could not be made"; exit 1; }; }      # the installer itself crashed once in four times
env_ cad
$S/mamba/envs/cad/bin/python -c 'import build123d,pytetwild,threadpoolctl' 2>/dev/null || $S/mamba/envs/cad/bin/python -m pip install --no-deps -r $T/pip.txt
if [ ! -d $S/xlib ]; then mkdir -p $S/xlib      # Blender looks for a screen's libraries even when it has no screen
  for l in EGL GL GLX GLdispatch ICE SM X11-xcb X11 Xau Xdmcp Xext Xfixes Xi Xrender Xxf86vm uuid xcb xkbcommon; do for f in $S/mamba/envs/cad/lib/lib$l.so.[0-9]*; do ln -s $f $S/xlib/; done; done; fi
B=$S/browser      # the browser the page is tested in: Chromium without a window, with its own libraries and one typeface, from the npm registry (package @sparticuz/chromium), held against its hash
if [ ! -x $B/chromium ]; then rm -rf $B; mkdir -p $B/lib; curl -fL https://registry.npmjs.org/@sparticuz/chromium/-/chromium-158.0.0.tgz -o $B/p.tgz
  echo "466fc9836bbb495600cff193a8083822a1a86b5543644baa5bc38f21ef764ffbd46b7dabf98e6720cecc9e41485e68e4041123ff839ece852753eaec2f1633fe  $B/p.tgz" | sha512sum -c --quiet; tar xzf $B/p.tgz -C $B package/bin
  (cd $B/package/bin; $S/mamba/envs/cad/bin/node -e 'const z=require("zlib"),fs=require("fs");for(const f of fs.readdirSync("."))if(f.endsWith(".br"))fs.writeFileSync(f.slice(0,-3),z.brotliDecompressSync(fs.readFileSync(f)))'
  for t in *.tar; do tar xf $t -C $B; done; mv chromium $B/chrome); chmod +x $B/chrome; rm -rf $B/package $B/p.tgz; echo "<?xml version=\"1.0\"?><fontconfig><dir>$B/fonts</dir><cachedir>$B/fonts-cache</cachedir></fontconfig>" > $B/fonts.conf
  printf '#!/bin/sh\nB=$(dirname "$(readlink -f "$0")"); export FONTCONFIG_FILE=$B/fonts.conf LD_LIBRARY_PATH=$B/lib:$B; exec $B/chrome "$@"\n' > $B/chromium; chmod +x $B/chromium; fi
[ -f $S/env.sh ] || cat > $S/env.sh <<'X'
export MAMBA_ROOT_PREFIX=$HOME/shop/mamba
export PATH=$HOME/shop/mamba/envs/cad/bin:$HOME/shop/blender:$HOME/shop/bin:$PATH
export LD_LIBRARY_PATH=$HOME/shop/xlib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
X
grep -q CHROMIUM $S/env.sh || echo 'export CHROMIUM=${CHROMIUM:-$HOME/shop/browser/chromium}' >> $S/env.sh
if [ "$1" = figure ] && [ ! -x $S/blender/blender ]; then mkdir -p $S/blender; curl -fL https://download.blender.org/release/Blender4.2/blender-4.2.23-linux-x64.tar.xz | tar -xJ --strip-components=1 -C $S/blender; fi
. $S/env.sh; cd "$(dirname "$0")/page"; [ -d node_modules ] || npm ci
echo "ready. Next: . ~/shop/env.sh && ./check.sh"
