#!/bin/bash
# EX-GC83 runs (PI go-ahead 2026-12-02 17:57 UTC). h = 0.15 states built first in the main process.
set -e; cd "$(dirname "$0")/.."; mkdir -p local_raw/EX-GC83
python -c "import os,sys;os.environ['EXGC82_LM']='9.6';sys.path.insert(0,'src');import exgc83 as A;A.X.load();print(A.Z.states(0.15)[2])"
for s in c d r; do python src/exgc83.py run 0.15 $s > local_raw/EX-GC83/run_0.15_$s.log 2>&1 & done
wait
for s in c d r; do python src/exgc83.py run 0.2 $s > local_raw/EX-GC83/run_0.2_$s.log 2>&1 & done
wait; echo ALLDONE
