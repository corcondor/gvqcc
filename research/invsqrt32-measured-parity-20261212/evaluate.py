"""Exact zero-coin phase replay, including two controls and a tree diagnostic.
Inputs x correspond to packed bits x-1. Integer units here are 2^-64 turns.
"""
from pathlib import Path
from fractions import Fraction
import json, math, sys, csv
import numpy as np
import kickmix as km
sys.path.insert(0, 'upstream')
from capture import replay, unpack, N
from emit import parent_lines

def add(state,weight,mask):
    hi,lo=state
    w=weight*(1<<128)
    assert w.denominator==1
    v=int(w)%(1<<128)
    u=unpack(mask).astype(np.uint64)
    inc=np.uint64(v%(1<<64))*u
    lo+=inc
    hi+=np.uint64(v>>64)*u+(lo<inc)
def phase(rows):
    rot,sign,_=replay(rows, set())
    state=(unpack(sign).astype(np.uint64)<<63,np.zeros(N,np.uint64))
    angles=[]
    for i,wt,mask,wire in rot:
        add(state,wt,mask)
        if (wt*8).denominator!=1: angles.append((i,wt,mask,wire))
    return state,angles
def main(parent,circuit,out):
    roots=[math.isqrt((1<<130)//x) for x in range(1,N+1)]
    goal=np.fromiter((((z+1)//2)%(1<<64) for z in roots),np.uint64,count=N)
    tol=np.fromiter((z>>25 for z in roots),np.int64,count=N)
    del roots
    stats={}
    def record(name,state):
        hi,lo=state
        err=(hi+(lo>>63)-goal).view(np.int64)
        g=tol-np.abs(err)
        stats[name]=dict(violations=int(np.sum(g<0)),min_units=int(g.min()),min_turns=float(g.min()/2**64),min_at=int(g.argmin()+1),worst_ratio=float(np.max(abs(err)/tol)),worst_at=int(np.argmax(abs(err)/tol)+1))
        return g
    s,p=phase(parent_lines(parent))
    assert len(p)==33 and p[16][0]==10984 and p[27][0]==11529
    record('parent',s)
    add(s,-p[16][1],p[16][2])
    record('delete_only',s)
    del s
    s,q=phase(str(km.Circuit.from_file(circuit)).splitlines())
    assert len(q)==32
    new=[e for e in q if e[3]==18 and 11663<=e[0]<13440]
    assert len(new)==1
    q.remove(new[0])
    assert [i[2] for i in q]==[a[2] for i,a in enumerate(p) if i not in (16,27)]
    net=record('corrected',s)
    assert net.min()>0
    _,angle,mask,_=new[0]
    prev=p[27][2]
    flips=unpack(mask^prev).astype(bool)
    add(s,-angle,mask)
    add(s,angle,prev)
    old=record('retuned_without_correction',s)
    add(s,-angle,prev)
    add(s,angle,((1<<N)-1)^prev)
    changed=record('always_flip',s)
    assert np.array_equal(np.where(flips,changed,old),net)
    # One-dimensional optimum for unions of intervals with don't-care labels.
    def diagnose(margin):
        pos=old<margin; neg=changed<margin
        assert not np.any(pos&neg)
        required=pos[pos|neg]
        starts=required&~np.r_[False,required[:-1]]
        return dict(required=int(pos.sum()),forbidden=int(neg.sum()),indifferent=int((~pos&~neg).sum()),intervals=int(starts.sum()),optional_flips=int((flips&~pos).sum()),first_required=int(np.flatnonzero(pos)[0]+1),last_required=int(np.flatnonzero(pos)[-1]+1))
    stats['x_interval_tree']={str(m):diagnose(m) for m in [0,int(net.min())]}
    stats['total_flips']=int(flips.sum())
    stats['new_angle_turns']=float(angle)
    stats['scope']='all x, all-zero measurement transcript'
    path=Path(out)
    path.write_text(json.dumps(stats,indent=2)+'\n')
    with path.with_name('required.csv').open('w') as f:
        wr=csv.writer(f)
        wr.writerow(['x','prior','selector','old_margin_units','new_margin_units','required_for_pass'])
        for i in np.flatnonzero(old<net.min()):
            b=(prev>>int(i))&1
            wr.writerow([i+1,b,1-b,old[i],net[i],int(old[i]<0)])
    print(json.dumps(stats,indent=2))
if __name__=='__main__':main(*sys.argv[1:])
