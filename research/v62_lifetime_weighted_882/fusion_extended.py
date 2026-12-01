"""#435 weighted CRT + #432 borrowed DFS; same packed ABI, not raw S."""
import sys,inspect,json
from pathlib import Path
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P/'weighted/repro'))
import build_weighted as bw
s=(P/'borrowed/borrowed_dfs.py').read_text();s=s[s.index('def gen('):s.index("if __name__")]
s=s.replace('def gen(path,k=8):','def one(k=8,nwork=60):').replace('c=Writer();mobius12(c)','c=Writer()').replace('range(35)','range(1)').replace('t0=900-depth','t0=840+nwork-depth')
s=s[:s.index('    mobius12(c,True)')]+'    return c\n'
env=dict(bw.rq.__dict__);exec(s,env)
from functools import lru_cache
one=lru_cache(None)(env['one'])
import numpy as np
from collections import Counter

def append_mapped(w,p,root,amp,work):
    n=min(len(work),80); assert n>=26
    work=work[:n]; fixed=list(root)+list(amp)+list(work)
    assert len(set(fixed))==24+n
    width=PHYSICAL_WIDTH
    spare=[q for q in range(width) if q not in fixed]
    table=np.full(920,0xffffffff,dtype='<u4');table[:12]=root;table[12:24]=amp;table[24:24+len(spare)]=spare[:816];table[840:840+n]=work
    for k in range(1,10):
        raw=p.cols[k]
        if 2<=k<=7:
            old=np.frombuffer(raw,dtype='<u4');new=table[old];assert np.all(new<width)
            w.cols[k].extend(new.tobytes())
        else:w.cols[k].extend(raw)
    w.stats.update(p.stats)
PHYSICAL_WIDTH=int(sys.argv[1]) if len(sys.argv)>1 else 895
s0=inspect.getsource(bw.base.build).replace('def build(width,path):','def build_weighted(width,path):').replace('n=min(len(work),63)','n=min(len(work),80)').replace('stage1=sum(w.stats[k] for k in (49,177,48));anf.mobius12(w)','stage1=sum(w.stats[k] for k in (49,177,48));dual_mask(w);anf.mobius12(w)').replace('    apply_phase(lf.W(68),lf.W(69),loan+anc)','    anf.mobius12(w,True);dual_mask(w,True);anf.mobius12(w)\n    apply_phase(lf.W(68),lf.W(69),loan+anc)')
exec(s0,bw.env)
bw.env['virtual_phase']=lambda n:one(8,n)
bw.env['append_mapped']=append_mapped
out=P/f'WeightedBorrowed_{PHYSICAL_WIDTH}Q_RESEARCH.kmb'
r=bw.env['build_weighted'](PHYSICAL_WIDTH,out); print(json.dumps(r),flush=True);out.with_suffix('.json').write_text(json.dumps(r,indent=2))
