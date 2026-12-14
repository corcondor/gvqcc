#!/bin/bash
while pgrep -f rundel.sh >/dev/null; do sleep 5; done
for d in 0 2 4 6 8 10 12; do
  for e in $d $((d+1)); do
    ZW=-1 nice -n 5 timeout 150 ./tsa5 3000000 $((e+100)) $e 1.5 cur_n.txt < n.sig > dn_d${e}.out 2> dn_d${e}.err &
  done
  wait
done
