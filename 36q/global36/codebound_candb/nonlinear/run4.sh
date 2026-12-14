#!/bin/bash
cd /home/claude/nl
while kill -0 15177 2>/dev/null; do sleep 10; done
i=0
for d in $(seq 0 13); do for s in 1 2; do
  RS=300000 timeout 150 ./nl2 2000000000 $((600+d*10+s)) 0.5 $d 30 < hd.nl > sh_d${d}_$s.out 2> sh_d${d}_$s.err &
  i=$((i+1)); [ $((i%4)) -eq 0 ] && wait
done; done; wait
