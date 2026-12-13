"""Column generation for absolute synthesis margin on the submitted tape.

Original InvSqrt circuit by Syed Asad Ali. Probe one additional parity angle
at a live arithmetic frame. Pick the parity using the dual at the active phase
constraints and refit all fine angles. Only a full-domain margin increase that
more than pays for the new rotation may emit a candidate.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
from fractions import Fraction

import kickmix
import numpy as np
from scipy.optimize import linprog
import sym
from expected import count
from temporal_scan import Gate, Tape
from verify_submission_invsqrt import ProblemSpecInvSqrt, reference_values

UNIT=1<<64
SCALE=2**27
EMPTY=frozenset()


def scalar(t):
    return t.get(EMPTY,0)


def array(mask):
    arr=np.frombuffer(mask.to_bytes((sym.N+7)//8,'little'),dtype=np.uint8)
    return np.unpackbits(arr,bitorder='little',count=sym.N).astype(bool)


def fixed_prefix(rows):
    g=[Gate.read(i,r) for i,r in enumerate(rows)]
    state=Tape(0)
    no_coins={x.pos:{} for x in g if x.op=='HMR'}
    control=[]
    angles=[]
    phase=np.zeros(sym.N,dtype=np.uint64)
    for op in g:
        if op.op=='Z_POW':
            theta=float(op.other)
            phase_turn=round((theta%2)*2**63)%UNIT
            feature=array(scalar(sym.mul(state.q[op.wires[0]],state.guard(op))))
            phase[feature]+=np.uint64(phase_turn)
            if (4*theta)%1:
                control.append(feature)
                angles.append((op.pos,theta))
        state.apply(op,no_coins,True)
        state.rotations.clear()
    phase[array(scalar(state.sign))]+=np.uint64(1<<63)
    spec=ProblemSpecInvSqrt(width=22,max_x=sym.N,beta=Fraction(1),precision_bits=24,shots_per_x=1,system_qubits=36)
    target,tol=reference_values(spec,np.arange(1,sym.N+1,dtype=np.uint64))
    error=(phase-target).view(np.int64)
    return g,control,angles,error,tol.astype(np.int64)


def initial(error,tol):
    return np.unique(np.r_[np.arange(0,sym.N,4096),
                           np.argpartition(tol-error,1023)[:1024],np.argpartition(tol+error,1023)[:1024]])


def fit(features,error,tol,rows):
    a=np.stack([f[rows] for f in features],axis=1)
    weights=np.asarray(a,dtype=float)
    matrix=np.r_[np.c_[weights,np.ones(len(rows))],np.c_[-weights,np.ones(len(rows))]]
    b=np.r_[tol[rows]-error[rows],tol[rows]+error[rows]]/SCALE
    c=np.r_[np.zeros(len(features)),-1]
    sol=linprog(c,A_ub=matrix,b_ub=b,bounds=[(None,None)]*len(c),method='highs-ds')
    assert sol.success,sol.message
    return sol


def reduced_states(gates, rows, fine_positions):
    t=Tape(0)
    t.q=[sym.scalar(int.from_bytes(np.packbits((rows+1)>>i&1,bitorder='little'),'little')) for i in range(22)]+[{} for _ in range(14)]
    t.one=sym.scalar((1<<len(rows))-1)
    t.stack=[t.one]
    coins={g.pos:{} for g in gates if g.op=='HMR'}
    locations={}
    paid=0
    both=set(fine_positions)
    for q in gates:
        i=q.pos
        if q.op in ('CCX','CSWAP'):
            paid+=1
        if (i in both or (q.op in ('CCX','CSWAP') and paid%7==0) or i%401==0) and t.stack==[t.one]:
            locations[i]=[scalar(x) for x in t.q]
        t.apply(q,coins,False)
    return locations


def score_features(pool, dual, cap=96):
    # Most active rows have exactly zero multiplier. Compress to signed
    # bit positions before trying parities of live signals.
    groups={}
    for i,w in enumerate(dual):
        if abs(w)>1e-10:
            rounded=round(w,10)
            groups[rounded]=groups.get(rounded,0)|(1<<i)
    ranked={}
    for at,signals in pool.items():
        live=[(j,v) for j,v in enumerate(signals) if v]
        for j,u in live:
            for k,v in [(-1,0)]+[(i,w) for i,w in live if i<j]:
                f=u^v
                if not f:
                    continue
                v0=abs(sum(w*(f&mask).bit_count() for w,mask in groups.items()))
                if f not in ranked:
                    ranked[f]=(v0,at,j,k)
    keys=sorted(ranked,key=lambda v:ranked[v],reverse=True)[:cap]
    return [(f,*ranked[f]) for f in keys]


def real_traces(gates, requests):
    t=Tape(0)
    coins={g.pos:t.coin(('coin',g.pos)) for g in gates if g.op=='HMR'}
    want={}
    out={}
    for at,j,k in requests:
        want.setdefault(at,[]).append((j,k))
    for g in gates[:max(want,default=0)+1]:
        if g.pos in want:
            for j,k in want[g.pos]:
                f=sym.add(t.q[j],t.q[k]) if k>=0 else t.q[j]
                if not any(f):
                    out[g.pos,j,k]=array(scalar(f))
        t.apply(g,coins,False)
    return out


def validate_fit(features,error,tol,rows):
    rows=rows.copy()
    for _ in range(14):
        result=fit(features,error,tol,rows)
        deltas=np.rint(result.x[:-1]*SCALE).astype(np.int64)
        residual=error.copy()
        for f,d in zip(features,deltas):
            residual[f]+=d
        margin=tol-np.abs(residual)
        min_margin=int(margin.min())
        predicted=round(result.x[-1]*SCALE)
        if predicted-min_margin<=64:return min_margin,deltas,True
        low=np.argpartition(margin,127)[:128]
        extension=np.union1d(rows,low)
        if len(extension)==len(rows):break
        rows=extension
    return min_margin,deltas,False


def synthesis_cost(margin,rot):
    if margin<=0:return math.inf
    return rot*(0.56*math.log2(rot*UNIT/(math.pi*margin))+5.3)/4


def main():
    a=argparse.ArgumentParser()
    a.add_argument('parent',type=Path)
    a.add_argument('output',type=Path)
    q=a.parse_args()
    t=str(kickmix.Circuit.from_file(str(q.parent))).splitlines()
    ops=t[23:]
    g,features,angles,error,tol=fixed_prefix(ops)
    rows=initial(error,tol)
    print('current',int((tol-np.abs(error)).min()),'LP rows',len(rows),flush=True)
    parent_margin=int((tol-np.abs(error)).min())
    baseline=fit(features,error,tol,rows)
    weights=baseline.ineqlin.marginals
    witnesses=weights[:len(rows)]-weights[len(rows):]
    pool=reduced_states(g,rows,[i for i,_ in angles])
    top=score_features(pool,witnesses)
    verified=[]
    for mask,h,at,j,k in top:
        probe=np.zeros(len(rows),dtype=bool)
        for p in range(len(rows)):
            probe[p]=(mask>>p)&1
        # Refit the sampled approximate column before allocating full traces.
        proxy=[f[rows] for f in features]+[probe]
        result=fit(proxy,error[rows],tol[rows],np.arange(len(rows)))
        m=round(result.x[-1]*SCALE)
        verified.append((m,h,at,j,k))
    verified.sort(reverse=True)
    print('sample top',verified[:8],flush=True)
    contenders=verified[:8]
    physical=real_traces(g,[(at,j,k) for _,_,at,j,k in contenders])
    all_trials=[]
    best=None
    for guess,h,at,j,k in contenders:
        f=physical.get((at,j,k))
        if f is None:continue
        m,deltas,converged=validate_fit(features+[f],error,tol,rows)
        net=synthesis_cost(m,len(angles)+1)-synthesis_cost(parent_margin,len(angles))
        all_trials.append(dict(cut=at,wires=[j,k],margin=m,delta_synthesis=net,converged=converged))
        print(all_trials[-1],flush=True)
        if net<0 and (best is None or net<best[0]):best=(net,at,j,k,deltas)
    report={'parent_sha':hashlib.sha256(q.parent.read_bytes()).hexdigest(),'original_margin':parent_margin,
            'frames':len(pool),'trial_candidates':len(top),'candidate':None,'trials':all_trials}
    if best:
        net,at,j,k,deltas=best
        mid={pos:theta+float(delta)/(UNIT>>1) for (pos,theta),delta in zip(angles,deltas)}
        inserted=float(deltas[-1])/(UNIT>>1)
        assert inserted and (4*inserted)%1
        out=[]
        for i,line in enumerate(ops):
            if i==at:
                op=[f'CX q{k} q{j}'] if k>=0 else []
                out+=op+[f'Z_POW q{j} {inserted:.19g}']+op
            if i in mid:
                words=line.split()
                words[2]=f'{mid[i]:.19g}'
                line=' '.join(words)
            out.append(line)
        c=kickmix.Circuit('\n'.join(t[:23]+out)+'\n')
        c.to_file(str(q.output),format='kmb')
        report['candidate']=count(str(q.output))
    q.output.with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')


if __name__=='__main__':main()

