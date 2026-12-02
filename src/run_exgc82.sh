#!/bin/bash
# EX-GC82 trimmed run (PI choice 2026-12-02): h = 0.2 dynamics on the 9.6 box, h = 0.15 statics on the 14.4 box.
set -e; cd "$(dirname "$0")/.."; mkdir -p local_raw/EX-GC82
EXGC82_LM=9.6 python src/exgc82.py states 0.2
for s in c d r; do EXGC82_LM=9.6 python src/exgc82.py run 0.2 $s 12 > local_raw/EX-GC82/run_$s.log 2>&1 & done
EXGC82_LM=14.4 python src/exgc82.py static 0.15 > local_raw/EX-GC82/static.log 2>&1 &
wait; echo ALLDONE
