#!/bin/sh
# turns src/core.js into C and builds the trainer: walker/train/build.sh
set -e; cd "$(dirname "$0")/.."; mkdir -p build runs; node train/js2c.mjs > build/core.h.new; cmp -s build/core.h.new build/core.h 2>/dev/null || mv build/core.h.new build/core.h; node train/base.mjs > build/base.txt
g++ -std=c++20 -O3 -march=native -ffp-contract=off -fno-math-errno -Wno-enum-compare train/ppo.cpp -o build/ppo.new -pthread && mv build/ppo.new build/ppo
