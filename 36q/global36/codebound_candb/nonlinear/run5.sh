#!/bin/bash
cd /home/claude/nl
while kill -0 15211 2>/dev/null; do sleep 10; done
i=0
run(){ RS=400000 timeout 600 ./nl3 4000000000 $1 40 -1 $2 $3 $4 $5 < $6 > v_$7.out 2> v_$7.err & i=$((i+1)); [ $((i%4)) -eq 0 ] && wait; }
for s in 1 2 3 4; do lam=$(( s<=2 ? 1 : 3 ));
 run $((900+s)) 8 6 9 $lam g3s.nl g3_$s
 run $((910+s)) 14,21 13 16 $lam js.nl j_$s
 run $((920+s)) 17 9 12 $lam c35.nl c35_$s
 run $((930+s)) 17 12 15 $lam w13.nl w13_$s
 run $((940+s)) 30 13 16 $lam hd.nl hd_$s
done; wait
