#!/bin/bash
cd /home/claude/nl; i=0
for d in 0 1 2 3 4 5 6; do for s in 1 2; do
  RS=300000 timeout 120 ./nl2 2000000000 $((d*10+s)) 0.5 $d 8 < g3s.nl > s3_d${d}_$s.out 2> s3_d${d}_$s.err &
  i=$((i+1)); [ $((i%4)) -eq 0 ] && wait
done; done; wait
for d in $(seq 0 13); do for s in 1 2; do
  RS=300000 timeout 150 ./nl2 2000000000 $((100+d*10+s)) 0.5 $d 14,21 < js.nl > sj_d${d}_$s.out 2> sj_d${d}_$s.err &
  i=$((i+1)); [ $((i%4)) -eq 0 ] && wait
done; done; wait
