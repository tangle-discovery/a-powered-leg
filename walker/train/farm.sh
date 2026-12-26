#!/bin/sh
# what the rented machine gets: portable programs (it has no compiler), the engine, the networks
set -e; cd "$(dirname "$0")/.."; train/build.sh; F="-std=c++20 -O3 -march=x86-64-v3 -ffp-contract=off -fno-math-errno -Wno-enum-compare -w"; mkdir -p farm; node train/js2c.mjs > build/parity_core.h; sed "s#../build/core.h#parity_core.h#" train/parity.cpp > build/parity.cpp
g++ $F -static train/ppo.cpp -o farm/ppo -pthread; g++ $F -static train/teach.cpp -o farm/teach -pthread; g++ $F -static build/parity.cpp -o farm/parity; cp build/base.txt farm/
