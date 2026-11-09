#!/bin/bash
# decoy-rate sensitivity: measured (C2 mixtures), 0%, 1%. Sequential (2 CPUs, 7 GB).
cd /home/claude/realdata
M=measured:shift/mixtures.json:shift/C2_real/feature_fit.tsv:shift/C2_real/window_fit.tsv
for s in 1 2 3; do [ -f semisyn_meas/all4/s$s/truth.tsv ] || python3 -I scripts/semisyn_build.py raw/GSE280899_slim features.pkl semisyn_meas/all4/s$s all4 all4 $s 0.10 1 $M; done
[ -f semisyn_r0/all4/s1/truth.tsv ] || python3 -I scripts/semisyn_build.py raw/GSE280899_slim features.pkl semisyn_r0/all4/s1 all4 all4 1 0.10 1 rate:0,0
[ -f semisyn_r1/all4/s1/truth.tsv ] || python3 -I scripts/semisyn_build.py raw/GSE280899_slim features.pkl semisyn_r1/all4/s1 all4 all4 1 0.10 1 rate:0.01,0.01
echo BUILT
until grep -q FEATDONE feat_run.log; do sleep 20; done
for d in semisyn_meas/all4/s1 semisyn_r0/all4/s1 semisyn_r1/all4/s1 semisyn_meas/all4/s2 semisyn_meas/all4/s3; do
  mkdir -p $d/out
  [ -f $d/out/flipper_INf.tsv ] || Rscript /home/claude/clip-dart-claude/benchmark/R/run_competitors.R $d/counts.tsv $d/samples.tsv $d/out ctrl trt edger_int,deseq2_int_paired,dewseq,flipper_INg,flipper_INf /home/claude/ext/flipper/tools 10 line > $d/r.log 2>&1
  [ -f $d/out/nbglm_gene.tsv ] || python3 -I scripts/semisyn_nbglm.py $d /home/claude/userproj/scripts >> $d/py.log 2>&1
  VARIANTS=dart,dart_robust_t_indep,dart_feat python3 -I scripts/semisyn_dart.py $d >> $d/dart.log 2>&1
  echo "done $d $(date +%T)"
done
echo ALLDONE2
