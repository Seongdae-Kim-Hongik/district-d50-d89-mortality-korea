#!/bin/bash
# Part of the public analysis code for deaths from blood and immune disorders (ICD-10 D50-D89) in Korean districts, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
source ${ST_PROJECT}/env.sh
RCLOG="$L/run_bldd_rc.log"; LG="$L/logs"; mkdir -p "$LG"
rcl(){ echo "$(date '+%F %T') rc=$2 $1" >> "$RCLOG"; }
wr(){ while [ $(pgrep -f 'bin/exec/R --no-echo' | wc -l) -ge 12 ]; do sleep 60; done; }
bash -n "$0" || { rcl precheck_bash 1; exit 1; }
Rscript -e "invisible(parse('$SC/81_fit_inla_bldd.R'))" || { rcl precheck_parse 1; exit 1; }
python3 -c "import pandas as pd;g=pd.read_csv('$L/gate/tables/G02b_outcome_poisson_flags.csv');assert len(g)<=5,len(g)" || { rcl precheck_outcome_gate 1; exit 1; }
rcl precheck 0
export TAG=BLDD ST_VER=${ST_VER:-v2} ST_THREADS=1 ST_GRAPH="$L/graph_593.graph"
cd "$SC"; ST_MV_DEFER=1 ST_MV_PARTS=4 "$SC/rslot.sh" Rscript 81_fit_inla_bldd.R BLDD > "$LG/81_main_${ST_VER}.log" 2>&1; rc=$?; rcl "81_main_${ST_VER}" $rc
echo DONE rc=$rc; exit $rc
