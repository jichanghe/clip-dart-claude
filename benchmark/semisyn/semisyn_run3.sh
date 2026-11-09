#!/bin/bash
# measured rates from the validated estimator (C2 mixtures, shift/mixtures_py.json) + extra seeds for 0% and 1%
cd /home/claude/realdata
M=measured:shift/mixtures_py.json:C2_real/feature:C2_real/window
B="python3 -I scripts/semisyn_build.py raw/GSE280899_slim features.pkl"
SETS=""
for s in 1 2 3; do d=semisyn_measpy/all4/s$s; [ -f $d/truth.tsv ] || $B $d all4 all4 $s 0.10 1 $M; SETS="$SETS $d"; done
for s in 2 3; do
  d=semisyn_r0/all4/s$s; [ -f $d/truth.tsv ] || $B $d all4 all4 $s 0.10 1 rate:0,0; SETS="$SETS $d"
  d=semisyn_r1/all4/s$s; [ -f $d/truth.tsv ] || $B $d all4 all4 $s 0.10 1 rate:0.01,0.01; SETS="$SETS $d"
done
echo BUILT
for d in $SETS; do
  mkdir -p $d/out
  [ -f $d/out/flipper_INf.tsv ] || Rscript /home/claude/clip-dart-claude/benchmark/R/run_competitors.R $d/counts.tsv $d/samples.tsv $d/out ctrl trt edger_int,deseq2_int_paired,dewseq,flipper_INg,flipper_INf /home/claude/ext/flipper/tools 10 line > $d/r.log 2>&1
  [ -f $d/out/nbglm_gene.tsv ] || python3 -I scripts/semisyn_nbglm.py $d /home/claude/userproj/scripts >> $d/py.log 2>&1
  [ -f $d/out/dart_feat.tsv ] || VARIANTS=dart,dart_robust_t_indep,dart_feat python3 -I scripts/semisyn_dart.py $d >> $d/dart.log 2>&1
  echo "done $d $(date +%T)"
done
echo ALLDONE3
