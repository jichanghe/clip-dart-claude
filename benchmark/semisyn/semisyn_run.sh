#!/bin/bash
# sequential: one dataset at a time (2 CPUs, 7 GB)
cd /home/claude/realdata
for d in semisyn_null/all4/s1 semisyn/all4/s*; do
  mkdir -p $d/out
  [ -f $d/out/flipper_INf.tsv ] || Rscript /home/claude/clip-dart-claude/benchmark/R/run_competitors.R $d/counts.tsv $d/samples.tsv $d/out ctrl trt edger_int,deseq2_int_paired,dewseq,flipper_INg,flipper_INf /home/claude/ext/flipper/tools 10 line > $d/r.log 2>&1
  [ -f $d/out/nbglm_gene.tsv ] || python3 -I scripts/semisyn_nbglm.py $d /home/claude/userproj/scripts >> $d/py.log 2>&1
  echo "done $d $(date +%T)"
done
echo ALLDONE
