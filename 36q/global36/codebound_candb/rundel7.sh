#!/bin/bash
cd /home/claude/tw
i=0
for d in $(seq 0 13); do for s in 1 2; do
  ZW=7,14 INIT=cur_j.txt DEL=$d RS=500000 timeout 90 ./tsa9 2000000000 $((600+d*10+s)) 0.5 c_j_act.txt < j.sig > j9_${d}_$s.out 2> j9_${d}_$s.err &
  i=$((i+1)); if [ $((i%4)) -eq 0 ]; then wait; fi
done; done; wait
for d in $(seq 0 9); do for s in 1 2; do
  ZW=1 INIT=cur_b.txt DEL=$d RS=500000 timeout 60 ./tsa9 2000000000 $((700+d*10+s)) 0.5 c_b_act.txt < g2b.sig > b9_${d}_$s.out 2> b9_${d}_$s.err &
  i=$((i+1)); if [ $((i%4)) -eq 0 ]; then wait; fi
done; done; wait
