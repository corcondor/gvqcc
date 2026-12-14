#!/bin/bash
cd /home/claude/tw
for d in 0 4 8 12; do
  for e in $d $((d+1)) $((d+2)) $((d+3)); do
    [ $e -gt 12 ] && continue
    ZW=10 nice -n 5 timeout 150 ./tsa5 3000000 $((e+200)) $e 1.5 cur_w.txt < w.sig > dw_d${e}.out 2> dw_d${e}.err &
  done
  wait
done
