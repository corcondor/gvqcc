#!/bin/bash
cd /home/claude/tw
while pgrep -f rundel5.sh >/dev/null; do sleep 5; done
i=0
for d in $(seq 0 9); do for s in 1 2; do
  ZW=1 INIT=cur_b.txt DEL=$d timeout 90 ./tsa8 1000000000 $((500+d*10+s)) 1.0 c_b_act.txt < g2b.sig > b8_${d}_$s.out 2> b8_${d}_$s.err &
  i=$((i+1)); if [ $((i%4)) -eq 0 ]; then wait; fi
done; done; wait
