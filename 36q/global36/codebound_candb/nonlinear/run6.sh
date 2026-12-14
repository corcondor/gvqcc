#!/bin/bash
cd /home/claude/nl
while kill -0 15713 2>/dev/null; do sleep 10; done
for d in 0 1 3 4; do RS=1000000 timeout 900 ./nl2 8000000000 $((700+d)) 1.0 $d 17 < c35.nl > l_c35_d$d.out 2> l_c35_d$d.err & done; wait
