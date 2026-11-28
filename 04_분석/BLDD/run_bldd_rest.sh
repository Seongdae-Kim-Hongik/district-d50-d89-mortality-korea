#!/bin/bash
# Part of the public analysis code for deaths from blood and immune disorders (ICD-10 D50-D89) in Korean districts, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
source ${ST_PROJECT}/env.sh
T=BLDD; P=${P:-v2}; RS="$SC/rslot.sh"; GR="$L/graph_593.graph"; RCLOG="$L/run_bldd_rc.log"; LG="$L/logs"; mkdir -p "$LG"
rcl(){ echo "$(date '+%F %T') rc=$2 $1" >> "$RCLOG"; }
PIDS=(); NAMES=(); bgadd(){ PIDS+=("$1"); NAMES+=("$2"); }
waitall(){ local i rc; for i in "${!PIDS[@]}"; do wait "${PIDS[$i]}"; rc=$?; rcl "${NAMES[$i]}" "$rc"; done; PIDS=(); NAMES=(); }
bash -n "$0" || { rcl rest_precheck_bash 1; exit 1; }
for f in 81_fit_inla_bldd.R 81R_bldd_refit_lik.R 85_window_maps.R 88g_sens_suite.R 88h_ppc_varpart.R 88k_struct_kh.R; do Rscript -e "invisible(parse('$SC/$f'))" || { rcl "precheck_parse_$f" 1; exit 1; }; done
test -s "$L/results_$P/S7_multiverse_specs.csv" || { rcl rest_precheck_S7specs_$P 1; exit 1; }
rcl "rest_precheck_$P" 0
export TAG=$T ST_VER=$P ST_THREADS=1 ST_GRAPH="$GR" NCO=PERIO
if [ "$P" = std3 ]; then VERS="s577 s2 sc s8 known x2021 medaid"; else VERS="v2s577 v2s2 v2sc v2s8 v2known v2x2021 v2medaid"; fi
cd "$SC"
if [ "$P" = std3 ]; then RANGES="1-50 51-100 101-150 151-200"; else RANGES="1-32 33-64 65-96 97-127"; fi
for R in $RANGES; do ST_MV_RANGE=$R $RS Rscript 81_fit_inla_bldd.R $T > "$LG/81_mv_${P}_$R.log" 2>&1 & bgadd $! "81_mv_${P}_$R"; sleep 2; done
MVP=("${PIDS[@]}"); MVN=("${NAMES[@]}"); PIDS=(); NAMES=()
$RS Rscript 81R_bldd_refit_lik.R $T > "$LG/81R_$P.log" 2>&1 & bgadd $! "81R_refit_lik_$P"
for V in $VERS; do ( if [ ${V#v2} = s577 ]; then unset ST_GRAPH; fi; ST_VER=$V ST_MV_N=2 ST_SENS_LITE=1 $RS Rscript 81_fit_inla_bldd.R $T ) > "$LG/81_$V.log" 2>&1 & bgadd $! "81_$V"; sleep 1; done
(cd "$SK" && python3 01_스크립트/87_window_grid.py $T $P) > "$LG/87_$P.log" 2>&1; rcl "87_window_grid_$P" $?
$RS Rscript 85_window_maps.R $T $P > "$LG/85_$P.log" 2>&1 & bgadd $! "85_window_maps_$P"
(cd "$SK" && python3 01_스크립트/88g_sens_prep.py $T $P PERIO) > "$LG/88gprep_$P.log" 2>&1; rcl "88g_sens_prep_$P" $?
for G in nb struct kh; do $RS Rscript 88k_struct_kh.R $G > "$LG/88k_${P}_$G.log" 2>&1 & bgadd $! "88k_${P}_$G"; sleep 1; done
for i in "${!MVP[@]}"; do wait "${MVP[$i]}"; rcl "${MVN[$i]}" $?; done
ST_MV_PARTS=4 $RS Rscript 81_fit_inla_bldd.R $T > "$LG/81_merge_$P.log" 2>&1; rcl "81_S7_merge_$P" $?
test -s "$L/results_$P/S7_multiverse_summary.csv" || rcl "S7_summary_missing_$P" 1
waitall
(cd "$SK" && python3 01_스크립트/86_yearly_maps_ehsa.py $T $P) > "$LG/86_$P.log" 2>&1; rcl "86_yearly_maps_ehsa_$P" $?
(cd "$SK" && ST_VER=$P python3 01_스크립트/86b_ehsa_modified_mk_bldd.py) > "$LG/86b_$P.log" 2>&1; rcl "86b_ehsa_mk_$P" $?
for G in 1 2 3 4 5 6; do GROUP=$G $RS Rscript 88g_sens_suite.R > "$LG/88g_${P}_$G.log" 2>&1 & bgadd $! "88g_${P}_$G"; sleep 1; done
$RS Rscript 88h_ppc_varpart.R > "$LG/88h_$P.log" 2>&1 & bgadd $! "88h_$P"
$RS Rscript 88k_struct_kh.R review > "$LG/88k_${P}_review.log" 2>&1 & bgadd $! "88k_${P}_review"
waitall
(cd "$SK" && TAG=$T ST_VER=$P python3 01_스크립트/89g_sens_combine.py $T $P) > "$LG/89g_$P.log" 2>&1; rcl "89g_sens_combine_$P" $?
echo ALL_DONE_$P; rcl "ALL_DONE_$P" 0
