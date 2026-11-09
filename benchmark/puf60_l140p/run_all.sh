#!/usr/bin/env bash
# All methods on PUF60 WT-V5 vs L140P (real + balanced mock). Resumable.
cd /home/claude/v5work
for n in real mock_balanced; do
  d=comp/WTV5_vs_L140P/$n; mkdir -p $d/out
  [ -f $d/out/flipper_INf.tsv ] || Rscript /home/claude/clip-dart-claude/benchmark/R/run_competitors.R $d/counts.tsv $d/samples.tsv $d/out ctrl trt edger_int,deseq2_int_paired,dewseq,flipper_INg,flipper_INf /home/claude/ext/flipper/tools 10 > $d/r.log 2>&1
  echo "R done $n $(date +%T)"
  [ -f $d/out/nbglm_gene.tsv ] || python3 -I /home/claude/realdata/scripts/semisyn_nbglm.py $d /home/claude/userproj/scripts >> $d/py.log 2>&1
  echo "nbglm done $n $(date +%T)"
  [ -f $d/out/dart_feat.tsv ] || VARIANTS=dart,dart_robust_t_indep,dart_feat python3 -I /home/claude/realdata/scripts/semisyn_dart.py $d >> $d/dart.log 2>&1
  echo "dart done $n $(date +%T)"
done
echo ALLDONE_V5
