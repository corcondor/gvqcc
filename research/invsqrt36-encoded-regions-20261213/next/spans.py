"""Exact information-capacity scan for all contiguous groups of candidate edits.
Any physical wire touched by the parent or replacement is held fixed. The
remaining D wires may be encoded conditional on the rest at the entrance.
Each group independently refers to the original early36 experiment.
"""
from union24 import *
import numpy as np
ALL=(1<<36)-1
def pack(state):
    v=np.zeros(sym.N,dtype=np.uint64)
    for j,col in enumerate(state.q):
        assert not any(col)
        if not col:continue
        f=col[frozenset()]
        v|=np.unpackbits(np.frombuffer(f.to_bytes((sym.N+7)//8,'little'),dtype='u1'),bitorder='little')[:sym.N].astype('u8')<<j
    return v
def mask(ops):
    return sum(1<<k for k in {int(w[1:]) for r in ops for w in r.split() if w.startswith('q') and int(w[1:])<36})
def lines(u):return [j for j in range(36) if u>>j&1]
def runs(x):
    a=np.sort(x);rows=np.flatnonzero(a[1:]!=a[:-1])+1
    z=np.diff(np.r_[0,rows,len(a)])
    return int(z.max()),int(a[0 if not (l:=int(z.argmax())) else rows[l-1]])
def problem():
    assert hashlib.sha256(EARLY.read_bytes()).hexdigest()==SHA
    s=str(kickmix.Circuit.from_file(str(EARLY))).splitlines()[23:]
    edits=list(windows(s));costs=json.load(open('union24.json'))['windows']
    assert len(edits)==len(costs)==24 and all([a,b]==d['parent'] for (a,b,_),d in zip(edits,costs))
    return s,edits,[-d['delta'] for d in costs]
def spanmask(s,edits,i):
    prev=edits[i][0];idle=ALL
    for b,e,r in edits[i:]:
        idle&=~mask(s[prev:e]+r);prev=e
        yield idle
def run():
    s,edits,gains=problem();st=sym.State();out=[];n=0
    for i,(a,_,_) in enumerate(edits):
        st.apply(s[st.clock:a]);v=pack(st)
        assert len(np.unique(v))==sym.N
        memo={};last=36
        for j,idle in enumerate(spanmask(s,edits,i),i):
            b=edits[j][1];k=idle.bit_count()
            if idle not in memo:
                memo[idle]=runs(v&(ALL^idle)) if idle else (1,int(v[0]));n+=int(bool(idle))
            m,r=memo[idle]
            h=k-(m-1).bit_length()
            assert 0<=h<=last
            last=h;idx=np.flatnonzero((v&(ALL^idle))==r)[:3]+1
            out.append(dict(first=i+1,last=j+1,cut=[a,b],dormant=lines(idle),max_fiber=m,capacity=h,
                     example_other=hex(r),first_inputs=idx.tolist(),gross_saving=sum(gains[i:j+1])))
    summary={}
    for h in [1,2]:
        ok=[u for u in out if u['capacity']>=h]
        summary[h]=dict(passing_spans=len(ok),passing_singletons=sum(u['first']==u['last'] for u in ok),best_one_span=max(ok,key=lambda x:x['gross_saving'],default=None))
    print(json.dumps(dict(sha256=SHA,N=sym.N,spans=len(out),nonempty_projection_sorts=n,summary=summary,
        warning='These are necessary capacity tests for side-informed compression, not circuit existence or cost certificates.',records=out),indent=1))
if __name__=='__main__':run()
