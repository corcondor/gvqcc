#!/bin/bash
# args: sig cur prefix
for d in 0 1 2 3 4 5 6 7 8 9; do
  for s in 1 2; do
    nice -n 5 timeout 150 ./tsa5 3000000 $((d*10+s)) $d 1.5 $2 < $1 > $3_d${d}_s$s.out 2> $3_d${d}_s$s.err &
  done
  wait
done
