#!/usr/bin/env bash
# All methods on every contrast directory under $1 (real and mock_balanced). Resumable.
# Needs: R with DESeq2, edgeR, DEWSeq, dplyr, tidyr, tibble, glue; Flipper checked out at commit b591a10 in $FLIPPER;
# Python with this package installed (clipdart) and statsmodels.
set -u
ROOT=$1; FLIPPER=${FLIPPER:-ext/flipper}; HERE=$(cd "$(dirname "$0")/../.." && pwd)
SHIM=$(mktemp -d); printf 'from clipdart.nbglm import fit_arm, size_factors_poscounts\n' > $SHIM/dart_nbglm.py
for D in "$ROOT"/*/real "$ROOT"/*/mock_balanced; do
  mkdir -p $D/out
  [ -f $D/out/flipper_INf.tsv ] || Rscript $HERE/benchmark/R/run_competitors.R $D/counts.tsv $D/samples.tsv $D/out ctrl trt \
      edger_int,deseq2_int_paired,dewseq,flipper_INg,flipper_INf $FLIPPER/tools 10 > $D/r.log 2>&1
  [ -f $D/out/nbglm_gene.tsv ] || python3 $HERE/benchmark/semisyn/semisyn_nbglm.py $D $SHIM >> $D/py.log 2>&1
  [ -f $D/out/dart_robust_t_indep.tsv ] || VARIANTS=dart,dart_robust_t_indep python3 $HERE/benchmark/semisyn/semisyn_dart.py $D >> $D/dart.log 2>&1
  echo "done $D $(date +%T)"
done
