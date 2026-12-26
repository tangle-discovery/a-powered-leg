#!/bin/bash
# farm_case.sh <name> <kind> key=value ...   on the farm: one case, from writing it to its result, on all processors given. kind: cylinder | leg | inside. Stand in the repository's folder
n=$1 k=$2; shift 2; mkdir -p air_run; AIR_KIND=$k AIR_PROCS=${FARM_CPUS:-8} bash analysis/air/leg.sh air_run/$n "$@"; r=$?; grep -h "cells:\|non-ortho\|skew\|Mesh OK\|Failed" air_run/$n/log.check; tail -4 air_run/$n/log | cut -c1-200; exit $r
