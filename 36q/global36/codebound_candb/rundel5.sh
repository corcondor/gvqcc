#!/bin/bash
cd /home/claude/tw
jobs=()
for d in $(seq 0 13); do for s in 1 2; do jobs+=("$d $s"); done; done
i=0
for j in "${jobs[@]}"; do set -- $j
  ZW=7,14 INIT=cur_j.txt DEL=$1 timeout 120 ./tsa8 1000000000 $((400+$1*10+$2)) 1.0 c_j_act.txt < j.sig > d8_$1_$2.out 2> d8_$1_$2.err &
  i=$((i+1)); if [ $((i%4)) -eq 0 ]; then wait; fi
done; wait
