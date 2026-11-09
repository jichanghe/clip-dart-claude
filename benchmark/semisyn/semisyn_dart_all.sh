#!/bin/bash
cd /home/claude/realdata
until grep -q ALLDONE semisyn/run.log; do sleep 30; done
until ! pgrep -f fdr_fix_eval >/dev/null; do sleep 30; done
for d in semisyn_null/all4/s1 semisyn/all4/s*; do
  [ -f $d/out/dart_robust_t_indep.tsv ] || /usr/bin/env python3 -c "import resource,subprocess,sys,time;t=time.time();r=subprocess.run(['python3','-I','scripts/semisyn_dart.py',sys.argv[1]]);print('ELAPSED',round(time.time()-t,1),'MAXRSS_GB',round(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss/1e6,2))" $d >> $d/dart.log 2>&1
  echo "dart done $d $(date +%T)"
done
echo DARTDONE
