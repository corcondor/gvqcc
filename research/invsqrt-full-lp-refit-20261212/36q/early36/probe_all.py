import os
import sys; sys.path.insert(0,'/home/claude/e36q')
exec(open('probe.py').read().split("best=None")[0].replace("bit=sys.argv[1]; N=int(sys.argv[2]); W=int(sys.argv[3])","bit=sys.argv[1]; N=int(sys.argv[2]); W=int(sys.argv[3])"))
import time
for t in [int(a) for a in sys.argv[4].split(',')]:
    s=S0[t]; live=[i for i in range(36) if s[i] and s[i]!=ONES]
    t1=time.time(); res=try_time(t,live); print(t,len(live),res[0],res[1:],round(time.time()-t1),flush=True)
