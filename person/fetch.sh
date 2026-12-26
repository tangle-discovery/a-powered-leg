#!/bin/sh
# Fetches what body.py and assets.py are made from (about 700 MB) into $PERSON_SRC (default ~/person_work/src). Licences: LICENCES.md.
# Needed only to remake person/src/; the person himself needs nothing from here.
set -e; S="${PERSON_SRC:-$HOME/person_work/src}"; mkdir -p "$S/deb/x" "$S/obja"; cd "$S"
[ -d mpfb2 ] || { git clone -q https://github.com/makehumancommunity/mpfb2 mpfb2; git -C mpfb2 checkout -q 30c159e4632ce72a6c0c6ec9650987cf432608cc; }
[ -f deb/mh.deb ] || curl -fsSL -o deb/mh.deb https://archive.debian.org/debian/pool/main/m/makehuman/makehuman-data_1.1.1-1.2_all.deb
O=https://huggingface.co/datasets/allenai/objaverse/resolve/main/glbs
[ -f obja/d9506d9a318e4c56ac3d8ab273bd2540.glb ] || curl -fsSL -o obja/d9506d9a318e4c56ac3d8ab273bd2540.glb $O/000-042/d9506d9a318e4c56ac3d8ab273bd2540.glb
[ -f obja/1c1d34d73fd94e6b9e8f82b1eb7194a0.glb ] || curl -fsSL -o obja/1c1d34d73fd94e6b9e8f82b1eb7194a0.glb $O/000-105/1c1d34d73fd94e6b9e8f82b1eb7194a0.glb
sha256sum -c <<'H'
d6b22d2dedd18e3405ab0bed76417816244e11c62f13b55277a8d01800caa85c  deb/mh.deb
b4398e45c875cf9307f05361b41298affccc2f800d3f3776a38595744bd5fa87  obja/d9506d9a318e4c56ac3d8ab273bd2540.glb
fb7209db19b4c54447ff6af4ea109c9fbd8d780f30b848575279786f7e899250  obja/1c1d34d73fd94e6b9e8f82b1eb7194a0.glb
H
[ -d deb/x/usr/share/makehuman ] || { (cd deb && ar p mh.deb data.tar.xz | tar xJf - -C x); }
