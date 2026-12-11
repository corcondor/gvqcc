#!/usr/bin/env python3
"""Cluster precision rotations by the paid gate cones they jointly keep alive."""
from argparse import ArgumentParser
import collections,hashlib,json,re
from pathlib import Path
import numpy as np
import kickmix as km
from fractions import Fraction
from polish import drop
PIN='c6a4eddc47ad363082e4414dd9038136a27590180ce5d7389dcf0421b896e522'
Q=re.compile(r'\bq(\d+)\b'); B=re.compile(r'\bb(\d+)\b')
U=1<<64
def fixed_drop(lines):
    for _ in range(40):
        n=drop(lines)
        if len(n)==len(lines):
            return n
        assert len(n)<len(lines)
        lines=n
    raise AssertionError('DCE did not converge')
def weights(lines):
    return [int(Fraction(l.split()[2])*(1<<63)) for l in lines if l.startswith('Z_POW ')]
def paid(lines):
    return sum(l.startswith(('CCX ','CSWAP ','CCZ ')) for l in lines)
def cones(L):
    q=list(range(34));k=34
    child=collections.defaultdict(set); direct=collections.defaultdict(set)
    fixed=set(range(22));paid_counts=collections.Counter();hmr={}; ends={};sites=[];pr=[]
    for i,l in enumerate(L):
        op,*a=l.split();w=list(map(int,Q.findall(l)))
        if op in ('X','CX','CCX'):
            for j in w[:-1]:
                if q[j]!=q[w[-1]]:child[q[j]].add(q[w[-1]])
            if op=='CCX':paid_counts[q[w[-1]]]+=1
            if ' if ' in l:fixed.update(q[j] for j in w)
        elif op=='HMR':
            j=w[0];coin=int(B.search(l)[1]);hmr[coin]=q[j];ends[q[j]]=i
            q[j]=k
            if j<22:fixed.add(k)
            k+=1
        elif op=='Z_POW':
            w0=Fraction(a[1])*(1<<63)
            sites.append(i)
            cid=len(sites)-1
            if w0.denominator==1 and w0.numerator%(1<<61):direct[q[w[0]]].add(cid)
            else:fixed.add(q[w[0]])
        elif op=='CZ' and ' if ' in l:
            coin=int(B.search(l)[1])
            if coin not in hmr:fixed.update(q[j] for j in w);continue
            for j in w:
                if q[j]!=hmr[coin]:child[q[j]].add(hmr[coin])
        elif op in ('APPEND_TO_REGISTER','REGISTER','PUSH_CONDITION','POP_CONDITION','BIT_INVERT','NEG'):pass
        else:fixed.update(q[j] for j in w)
    fixed.update(q) # unterminated segment may be anchored
    rev=collections.defaultdict(set)
    for t,neighbors in child.items():
        for x in neighbors:rev[x].add(t)
    # Maintain packed reachability and propagate only on change. Anchored
    # uses use bit 0; rotation j uses bit j+1.
    state=[int(i in fixed)|sum(1<<(j+1) for j in direct[i]) for i in range(k)]
    queue=collections.deque(i for i in range(k) if state[i])
    inq=set(queue)
    while queue:
        y=queue.popleft();inq.remove(y)
        for x in rev[y]:
            v=state[x]|state[y]
            if v!=state[x]:
                state[x]=v
                if x not in inq:queue.append(x);inq.add(x)
    G=collections.defaultdict(list)
    for t,pc in paid_counts.items():
        if state[t]&1 or not state[t]:continue
        mask=state[t]>>1;why=[]
        while mask:
            h=mask&-mask;why.append(h.bit_length()-1);mask^=h
        G[tuple(why)].append((t,pc,ends.get(t)))
    return G,sites,k
def drop_sites(L,sites,ss):
    gone={sites[j] for j in ss}
    return fixed_drop([l for i,l in enumerate(L) if i not in gone])
def main(a):
    assert hashlib.sha256(a.parent.read_bytes()).hexdigest()==PIN
    c=km.Circuit.from_file(str(a.parent));L=str(c).splitlines()
    base=paid(L); G,sites,segments=cones(L);W=weights(L)
    rows=[]
    for group,z in sorted(G.items(),key=lambda t:(len(t[0]),t[0])):
        out=drop_sites(L,sites,group)
        pp=base-paid(out)
        if pp<=0:continue
        mag=[abs(((W[j]+U//2)%U)-U//2) for j in group]
        rows.append(dict(rotations=group,paid_removed=pp,groups=sorted(z),abs_ticks=mag,ops_removed=len(L)-len(out)))
    rec=dict(parent=PIN,width=c.num_qubits,segments=segments,distinct_predicted_cones=len(G),static_base_paid=base,
             structural_zero_drop_paid=base-paid(fixed_drop(L)),rows=rows)
    a.out.write_text(json.dumps(rec,indent=2)+'\n')
    print('cone count',len(rows),'segments',segments,'prior paid',base,'largest',sorted(rows,key=lambda a:-a['paid_removed'])[:6],flush=True)
if __name__=='__main__':
    p=ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True);main(p.parse_args())
