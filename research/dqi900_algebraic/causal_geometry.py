"""Detect whole quadratic arithmetic with genuine in-place dependencies."""
from pathlib import Path
import json,sys
from causal_audit import extract

def basis(values):
    d={}
    for v in values:
        while v:
            p=v.bit_length()-1
            if p in d:v^=d[p]
            else:d[p]=v;break
    return list(d.values())

def analyze(r,reverse):
    M=[1<<i for i in range(900)];I=M.copy();q=[0]*900;atoms={};terms=[];first=0;results=[]
    def record(end):
        if len(terms)<400:return
        U=basis(v for a,b,w in terms for v in (a,b));W=basis(w for a,b,w in terms)
        pairing=basis(sum(((a&w).bit_count()&1)<<j for j,w in enumerate(W)) for a in U)
        results.append(dict(start=r['start'],end=r['end'],reverse=reverse,offset_start=first,offset_end=end,paid=len(terms),input_rank=len(U),output_rank=len(W),inplace_dependency_rank=len(pairing)))
    direction=range(len(r['ops'])-1,-1,-1) if reverse else range(len(r['ops']))
    for step,i in enumerate(direction):
        op=int(r['ops'][i]);a=int(r['a'][i]);b=int(r['b'][i]);t=int(r['t'][i])
        if op==33:M[b]^=M[a];I[a]^=I[b];q[b]^=q[a]
        elif op==34:M[a],M[b]=M[b],M[a];I[a],I[b]=I[b],I[a];q[a],q[b]=q[b],q[a]
        else:
            if q[a] or q[b]:
                record(step);M=[1<<j for j in range(900)];I=M.copy();q=[0]*900;atoms={};terms=[];first=step
            terms.append((M[a],M[b],I[t]));key=tuple(sorted((M[a],M[b])));idx=atoms.setdefault(key,len(atoms));q[t]^=1<<idx
    record(len(r['ops']));return results

if __name__=='__main__':
    source,intervals,out=map(Path,sys.argv[1:]);rows=extract(source,json.loads(intervals.read_text()));all=[]
    for r in rows:
        for reverse in [False,True]:
            v=analyze(r,reverse);all.extend(v)
            for x in v:
                if x['inplace_dependency_rank']>=x['output_rank']//3:print(json.dumps(x),flush=True)
    out.write_text(json.dumps(all,indent=2)+'\n');print('pieces',len(all),flush=True)
