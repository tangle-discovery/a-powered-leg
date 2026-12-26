#!/bin/sh
# on the rented machine: puts the programs where they are looked for, then does what it is asked
set -e; mkdir -p build runs; cp farm/base.txt build/; chmod +x farm/ppo farm/parity; exec "$@"
