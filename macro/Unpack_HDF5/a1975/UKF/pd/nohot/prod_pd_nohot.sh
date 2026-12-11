#!/usr/bin/env bash
# ======================================================================================
# H2 runs reprocessed WITHOUT the 159 hot pads (11 Dec 2026).
#
# Same chain as the standard H2 production, changing ONE thing: the 159 noisy pads of
# inhibit_hot_pads_a1975.txt are skipped by the unpacker. Per run:
#   0) FRIB    unpackFRIB_a1975_path.C: ion-chamber stream of the h5 -> run_XXXX_FRIB.root
#              (skipped if FRIBDIR already has it; the hot pads do not touch the IC)
#   1) reco    unpackReco_a1975_inhibit.C: h5 -> AtPSAMax(20) -> space charge (a1954 LUTs) -> TC(15, 7.5)
#   2) (p,d)   fitGenfitter_a1975.C, deuteron, arguments verbatim from prod_pd_catima.sh      } run at the
#   2b)(p,p)   optional (DO_PP=1): proton genfit with pid/proton_band.json, for the beam tilt  } same time
#   3) cache   pp/cache_pd_run.C (deuteron kinematics + IC) -> pdkin_run_XXXX.root; at the end hadd -> pd_kin_nohot.root
#
# PARALLELISM (many-core node). All runs are in flight at once (NPAR, default = number of runs). The recos read
# 12 GB of h5 each, so only RECOPAR of them run at the same time (disk-bound); as soon as a run's reco ends its
# fits start (CPU-bound, single-threaded, ~1 GB RAM each). With 84 runs: up to 168 fit processes with DO_PP=1.
# Measured on a laptop: reco ~25 min/run, deuteron fit ~2.6 h/run. Wall time on a big node ~ the recos queued
# through RECOPAR slots + one deuteron fit, i.e. a few hours if the disk keeps up.
# Disk: per run ~0.7 GB reco + ~0.2 GB (p,d) fit + ~1 GB FRIB (if made here) -> ~150-200 GB for 84 runs (+ protons).
#
# Needs the ATTPCROOT fixes (checked before starting): AtHDFUnpacker skips inhibited pads, AtFitterTask clears its
# output before an empty event, AtELossCATIMA uses catima::dedx (DedxMassic). Everything else (PID gates
# pid/*.json, dE/dx table, space-charge maps) is in git.
#
# Usage (run it inside tmux; resumable: every finished stage leaves a .done marker and is skipped on a rerun):
#   H5=/path/to/h5/ OUT=/path/to/output/ ./prod_pd_nohot.sh                    all runs 0106-0189
#   H5=... OUT=... DO_PP=1 ./prod_pd_nohot.sh 0106 0145 0179                   only these runs, protons too
# Quick test first (minutes):  NEV=200 DO_PP=1 H5=... OUT=/path/to/test/ ./prod_pd_nohot.sh 0106 0145
# Optional variables: GENFIT (GenFit install, default $HOME/fair_install/GenFitInst), FRIBDIR (existing
#   run_XXXX_FRIB.root, default $OUT/frib/), NPAR (runs in flight), RECOPAR (simultaneous recos, default 16).
# ======================================================================================
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ATTPC="${HERE%/macro/Unpack_HDF5/*}"          # the checkout this script lives in
U=$ATTPC/macro/Unpack_HDF5/a1975/UKF
GENFIT=${GENFIT:-$HOME/fair_install/GenFitInst}
H5=${H5:-}
OUT=${OUT:-}
DO_PP=${DO_PP:-0}
RECOPAR=${RECOPAR:-16}
NEV=${NEV:--1}                                # events per run; e.g. NEV=200 for a quick test (output in a test OUT!)

[ -n "$H5" ] && [ -n "$OUT" ] || { echo "Set H5 (folder with run_XXXX.h5) and OUT (output folder), e.g.
  H5=/data/a1975/h5/ OUT=/data/a1975/nohot/ $0"; exit 1; }
H5="${H5%/}/"; OUT="${OUT%/}/"
FRIBDIR=${FRIBDIR:-${OUT}frib/}; FRIBDIR="${FRIBDIR%/}/"

# config.sh reads unset variables: source it BEFORE set -u
source $ATTPC/build/config.sh >/dev/null 2>&1
export LD_LIBRARY_PATH=$GENFIT/lib:${LD_LIBRARY_PATH:-}
export ROOT_INCLUDE_PATH=$ATTPC/build/include:${ROOT_INCLUDE_PATH:-}
set -uo pipefail

RUNS="${*:-$(seq -f "%04g" 106 189)}"
NPAR=${NPAR:-$(echo $RUNS | wc -w)}
export ATTPC U H5 OUT DO_PP HERE FRIBDIR NEV
export RECO=${OUT}reco/ PDOUT=${OUT}gf_pd/ PPOUT=${OUT}gf_pp/ KIN=${OUT}pdkin/ LOG=${OUT}logs/ LOCKS=${OUT}.locks/ RECOPAR
mkdir -p "$RECO" "$PDOUT" "$PPOUT" "$KIN" "$LOG" "$FRIBDIR" "$LOCKS"

# ---- checks: the fixes must be in the sources AND in the build
fail=0
grep -q "IsInhibited(PadRef)" $ATTPC/AtUnpack/AtHDFUnpacker.cxx || { echo "!! AtHDFUnpacker does not skip inhibited pads (git pull)"; fail=1; }
grep -q "Clear the output FIRST" $ATTPC/AtReconstruction/AtFitterTask.cxx || { echo "!! AtFitterTask fix missing (git pull)"; fail=1; }
grep -q "DedxMassic" $ATTPC/AtTools/AtELossCATIMA.cxx || { echo "!! AtELossCATIMA fix missing (git pull)"; fail=1; }
for sl in AtUnpack/AtHDFUnpacker.cxx:libAtUnpack.so AtReconstruction/AtFitterTask.cxx:libAtReconstruction.so AtTools/AtELossCATIMA.cxx:libAtTools.so; do
  s=${sl%%:*}; l=${sl##*:}
  [ -e $ATTPC/build/lib/$l ] || { echo "!! $ATTPC/build/lib/$l not found"; fail=1; continue; }
  [ $ATTPC/$s -nt $ATTPC/build/lib/$l ] && { echo "!! $s is newer than $l: rebuild (cmake --build build -j)"; fail=1; }
done
[ -d $GENFIT/lib ] || { echo "!! GenFit not found in $GENFIT (set GENFIT=...)"; fail=1; }
[ -d "$H5" ] || { echo "!! h5 folder $H5 not found"; fail=1; }
command -v flock >/dev/null || { echo "!! flock not available"; fail=1; }
[ $fail -eq 0 ] || { echo "Fix the above and rerun."; exit 1; }

# one of RECOPAR slots: the reco waits here until fewer than RECOPAR recos are running
reco_slot() {
  while true; do
    for i in $(seq 1 $RECOPAR); do
      exec {fd}>"${LOCKS}slot$i"
      if flock -n $fd; then SLOT_FD=$fd; return 0; fi
      exec {fd}>&-
    done
    sleep 30
  done
}

fit_pd() {
  local run=$1 fo="${PDOUT}$1_genfitter_pd.root"
  [ -e "${fo}.done" ] && return 0
  (cd $U && root -l -b -q "pipeline/fitGenfitter_a1975.C(\"${run}\",$NEV,\"$RECO\",\"_pd\",\"$PDOUT\",\
-2.85,2,5,\"deuteron_H2_catima.txt\",\"pid/deuteron_band.json\",4.0,kTRUE,1000010020,2.0135532,1,kFALSE,\"ATTPC_H300torr_RT\",kTRUE,kTRUE,kFALSE,3.308e-5,kTRUE)") \
    > "${LOG}gf_pd_${run}.log" 2>&1
  if grep -qi 'segmentation violation' "${LOG}gf_pd_${run}.log" || [ ! -s "$fo" ]; then
    echo "[FAIL fit pd] $run  (see ${LOG}gf_pd_${run}.log)"; rm -f "$fo"; return 1
  fi
  grep -q "CATIMA material model: MSC ON, straggling ON" "${LOG}gf_pd_${run}.log" || echo "[WARN] $run: CATIMA banner missing"
  grep -q "back-extrapolation to the beam axis: ON" "${LOG}gf_pd_${run}.log" || echo "[WARN] $run: back-extrapolation banner missing"
  touch "${fo}.done"; echo "[fit pd ok] $run  $(date '+%d %H:%M')"
}

fit_pp() {
  local run=$1 fp="${PPOUT}$1_genfitter_Er.root"
  [ -e "${fp}.done" ] && return 0
  (cd $U && root -l -b -q "pipeline/fitGenfitter_a1975.C(\"${run}\",$NEV,\"$RECO\",\"_Er\",\"$PPOUT\",\
-2.85,2,5,\"\",\"pid/proton_band.json\",4.0,kTRUE,2212,1.00727646,1,kFALSE,\"ATTPC_H300torr_RT\",kFALSE,kFALSE,kFALSE,0,kTRUE,kTRUE,kTRUE)") \
    > "${LOG}gf_pp_${run}.log" 2>&1
  if grep -qi 'segmentation violation' "${LOG}gf_pp_${run}.log" || [ ! -s "$fp" ]; then
    echo "[FAIL fit pp] $run  (see ${LOG}gf_pp_${run}.log)"; rm -f "$fp"; return 1
  fi
  touch "${fp}.done"; echo "[fit pp ok] $run  $(date '+%d %H:%M')"
}

one() {
  r="$1"; run="run_${r}"
  [ -s "${H5}${run}.h5" ] || { echo "[no h5] $run"; return 0; }
  fr="${FRIBDIR}${run}_FRIB.root"; rc="${RECO}${run}_reco.root"

  # ---------------- 0+1) FRIB stream and reco without hot pads, inside a disk slot
  if [ ! -s "$fr" ] || [ ! -e "${rc}.done" ]; then
    reco_slot
    if [ ! -s "$fr" ]; then
      (cd $HERE && root -l -b -q "unpackFRIB_a1975_path.C(\"$H5\",\"$run\",$NEV,\"$FRIBDIR\")") > "${LOG}frib_${run}.log" 2>&1
      grep -q "^Done. Output" "${LOG}frib_${run}.log" || { echo "[FAIL frib] $run  (see ${LOG}frib_${run}.log)"; rm -f "$fr"; }
    fi
    if [ ! -e "${rc}.done" ]; then
      (cd $HERE && root -l -b -q "unpackReco_a1975_inhibit.C(\"$H5\",\"$run\",$NEV,kFALSE,\"$RECO\",kTRUE,\"$HERE/inhibit_hot_pads_a1975.txt\")") \
        > "${LOG}reco_${run}.log" 2>&1
      if grep -qi 'segmentation violation' "${LOG}reco_${run}.log" || ! grep -q "Done reconstruction" "${LOG}reco_${run}.log" \
         || { [ "$NEV" = "-1" ] && [ "$(stat -c%s "$rc" 2>/dev/null || echo 0)" -lt 20000000 ]; }; then
        echo "[FAIL reco] $run  (see ${LOG}reco_${run}.log)"; rm -f "$rc"; exec {SLOT_FD}>&-; return 1
      fi
      touch "${rc}.done"; echo "[reco ok] $run  $(date '+%d %H:%M')"
    fi
    exec {SLOT_FD}>&-   # free the disk slot
  fi

  # ---------------- 2) fits, (p,d) and (p,p) at the same time
  fit_pd $run &
  [ "$DO_PP" = "1" ] && fit_pp $run &
  wait

  # ---------------- 3) cache with the ion chamber
  fo="${PDOUT}${run}_genfitter_pd.root"
  if [ -e "${fo}.done" ] && [ ! -e "${KIN}pdkin_${run}.root.done" ]; then
    [ -s "$fr" ] || echo "[WARN] $run: no $fr -> ic = -1 for this run"
    (cd $U && root -l -b -q "pp/cache_pd_run.C(\"$run\",\"${KIN}pdkin_${run}.root\",\"$PDOUT\",\"$FRIBDIR\",\"_genfitter_pd\")") \
      > "${LOG}cache_${run}.log" 2>&1
    # the IC is matched by entry number: both files must have the same number of events
    root -l -b -q -e "TFile a(\"$fo\"); TFile b(\"$fr\"); auto ta=(TTree*)a.Get(\"cbmsim\"); auto tb=(TTree*)b.Get(\"cbmsim\");
      if(ta&&tb&&ta->GetEntries()!=tb->GetEntries()) printf(\"[WARN] $run: %lld fit entries vs %lld FRIB entries, IC misaligned\\n\",ta->GetEntries(),tb->GetEntries());" 2>/dev/null | grep WARN
    [ -s "${KIN}pdkin_${run}.root" ] && touch "${KIN}pdkin_${run}.root.done" && echo "[cache ok] $run"
  fi
}
export -f one fit_pd fit_pp reco_slot

echo "=== H2 without hot pads: $(echo $RUNS | wc -w) runs, $NPAR in flight, $RECOPAR recos at a time, DO_PP=$DO_PP"
echo "=== start $(date) | code $ATTPC | h5 $H5 | out $OUT | FRIB $FRIBDIR"
printf '%s\n' $RUNS | xargs -P "$NPAR" -I{} bash -c 'one "$@"' _ {}
ls ${KIN}pdkin_run_*.root >/dev/null 2>&1 && hadd -f ${OUT}pd_kin_nohot.root ${KIN}pdkin_run_*.root > /dev/null
echo "=== done $(date): $(ls ${RECO}*_reco.root.done 2>/dev/null | wc -l) reco, $(ls ${PDOUT}*.done 2>/dev/null | wc -l) pd fits,\
 $(ls ${PPOUT}*.done 2>/dev/null | wc -l) pp fits, $(ls ${KIN}*.done 2>/dev/null | wc -l) caches -> ${OUT}pd_kin_nohot.root"
