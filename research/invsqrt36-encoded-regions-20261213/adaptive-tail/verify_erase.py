from emit import *
import sys,os
from pathlib import Path
sys.path.insert(0,str(Path('base').resolve()))
import sym
from expected import count
import kickmix
orig=str(kickmix.Circuit.from_file('early36.kmb')).splitlines()
s=orig[23:]
st=sym.State()
st.apply(s[:20157])
for j,V in enumerate([V1,V2],1):
    seq=erase(j)
    start=st.fork()
    for k,v in V.items():
        t=0
        for w in range(1,11):
            if v>>(w-1)&1:t^=(1<<(4**w-1))-1
        start.q[k]=sym.scalar(t)
    end=start.fork();end.apply(seq,True)
    assert len(set(end.hmr))==len(end.hmr)
    assert not end.sign
    for k,q in enumerate(end.q):
        assert q==({} if k in (V.keys()-{13}) else start.q[k]),k
    print(j,len(seq),end.hmr,'ok',flush=True)
    fn=f'erase{j}.kmb'
    kickmix.Circuit('\n'.join(orig[:23]+seq)+'\n').to_file(fn,format='kmb')
    z=count(fn);print(z,flush=True)
    assert z['mean_paid']==[6.875,7][j-1]
