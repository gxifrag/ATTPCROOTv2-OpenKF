#!/bin/bash
# Resolution per generated state AND per theta_cm slice (Jie, 27 Nov 2026): reruns res_ex_C16.C on the EXISTING grid
# fits (no new simulation or fit) with the per-event tree on and the CATIMA beam as on data
# ((p,d) 183.5 MeV, H2 3.308e-5; (d,t) 184.0 MeV, D2 6.61e-5). Output: $OUT/fit/res_tcm/<r>_<point>_<cfg>.root
source ~/fair_install/ATTPCROOTv2-OpenKF/build/config.sh >/dev/null 2>&1
OUT=${OUT:-/media/georgina/Aurio/Georgina/resolution_C16}; HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p $OUT/fit/res_tcm
one(){ # r point Ex seed cfg
  r=$1; J=$2_s$4; c=$5
  case "$r$c" in pdstd) F=$OUT/fit/pd/${J}_ukf.root ;; *) F=$OUT/fit/$r/${J}_ukf_$c.root ;; esac
  [ -s "$F" ] || { echo "MISSING $F"; return; }
  if [ $r = pd ]; then CE=183.5; CR=3.308e-5; else CE=184.0; CR=6.61e-5; fi
  (cd $HERE && root -l -b -q "res_ex_C16.C(\"$OUT/$r/work/$J/${J}_sim.root\",\"$F\",\"$r\",$3,\"$OUT/fit/res_tcm/${r}_${J}_$c.root\",-1,-1,-1e9,1e9,-1,1e9,-1,181,$CE,$CR,kTRUE)" 2>&1 | grep '^RESULT' | sed "s/^RESULT/RESULT $c/")
}
export -f one; export OUT HERE
{
for c in std prod; do printf "pd gs 0.0 5001 $c\npd ex1 0.740 5002 $c\npd g1 1.0 5003 $c\npd g2 2.0 5004 $c\npd ex2 3.103 5005 $c\npd ex3 4.657 5006 $c\npd g6 6.0 5007 $c\npd g7 7.0 5008 $c\n"; done
for c in prod alt; do printf "dt gs 0.0 6001 $c\ndt ex1 0.740 6002 $c\ndt g1 1.0 6003 $c\ndt g2 2.0 6004 $c\ndt ex2 3.103 6005 $c\ndt ex3 4.657 6006 $c\ndt g6 6.0 6007 $c\ndt ex4 6.358 6008 $c\ndt g7 7.0 6009 $c\ndt g8 8.0 6010 $c\n"; done
} | xargs -P ${NPAR:-8} -L 1 bash -c 'one "$@"' _
