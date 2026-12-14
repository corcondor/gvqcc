#!/bin/bash
cd /home/claude/nl
while kill -0 14993 2>/dev/null; do sleep 10; done
i=0
for d in $(seq 0 9); do for s in 1 2; do
  RS=300000 timeout 150 ./nl2 2000000000 $((200+d*10+s)) 0.5 $d 17 < c35.nl > sc_d${d}_$s.out 2> sc_d${d}_$s.err &
  i=$((i+1)); [ $((i%4)) -eq 0 ] && wait
done; done; wait
for d in $(seq 0 12); do for s in 1 2; do
  RS=300000 timeout 150 ./nl2 2000000000 $((400+d*10+s)) 0.5 $d 17 < w13.nl > sw_d${d}_$s.out 2> sw_d${d}_$s.err &
  i=$((i+1)); [ $((i%4)) -eq 0 ] && wait
done; done; wait
