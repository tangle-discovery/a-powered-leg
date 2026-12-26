#!/bin/bash
# on the farm: both experiments and the box, all meshes, then the summary. Stand in the repository's folder
AIR_JOBS=${FARM_CPUS:-8} bash analysis/air/validate.sh air_run && python analysis/air/result.py air_run
