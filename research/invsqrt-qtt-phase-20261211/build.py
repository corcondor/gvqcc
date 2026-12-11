#!/usr/bin/env python3
"""Compile block QTT phase to an actual deterministic KickMix tape.

Model: diagonal rank-4 Gauss--Laguerre tensor train per dyadic prefix tile.
Lowering: signed multilinear phase terms, shared reversible conjunction trie,
clean grouped prefix, no readout/measurements/host-dependent branches.
"""
from __future__ import annotations

import argparse
from collections import Counter
from decimal import Decimal, localcontext
import hashlib
import json
import math
from pathlib import Path
import numpy as np
from scipy.special import roots_genlaguerre
import kickmix as km

MAX = 3_133_452
MOD = 1 << 64
MASK64 = MOD - 1
SCRATCH = tuple(range(23, 31))
FLAG = 22
def coefs(L: int, width: int, rank: int) -> np.ndarray:
    """Coefficient of product of b_j for every subset: exact TT-to-ANF contraction."""
    t, ws = roots_genlaguerre(rank, -.5)
    result = np.zeros(width, dtype=np.float64)
    for a, weight in zip(t, ws / math.sqrt(math.pi * L)):
        v = np.array([weight])
        for j in range(width.bit_length() - 1):
            v = np.concatenate((v, v * np.expm1(-a * (1 << j) / L)))
        result += v
    return result

def tiles(p: int):
    for j in range(22):
        w = 1 << max(0, j-p)
        for L in range(1 << j, min(1 << (j+1), MAX+1), w):
            yield L, w

def retained(L, w, rank, prune):
    c = coefs(L, w, rank)
    order = np.argsort(np.abs(c), kind='stable')
    budget = prune * 2**-24 / math.sqrt(L + w - 1)
    k = np.searchsorted(np.cumsum(np.abs(c[order])),budget)
    c[order[:k]] = 0
    # Use exact dyadic wording for emitted phase; uint64 addition is modulo turns.
    return {int(s): int(round(float(c[s]) * MOD)) & MASK64 for s in np.flatnonzero(c)}

def op(name, *args):
    return name + ' ' + ' '.join(f'q{x}' for x in args)

def chain(ctrl, target, tmp):
    assert set(ctrl).isdisjoint([target,*tmp]) and target not in tmp
    if len(ctrl)==0:return [op('X',target)]
    if len(ctrl)==1:return [op('CX',ctrl[0],target)]
    k=len(ctrl)-2
    assert len(tmp)>=k
    gs=[]; current=ctrl[0]
    for j, q in enumerate(ctrl[1:-1]):
        gs.append(op('CCX',current,q,tmp[j]))
        current=tmp[j]
    return gs+[op('CCX',current,ctrl[-1],target)]+gs[::-1]

def grouped_and(ctrl, target):
    if len(ctrl)<=10:return chain(ctrl,target,SCRATCH)
    groups=[ctrl[k:k+6] for k in range(0,len(ctrl),6)]
    flags=SCRATCH[:len(groups)]
    tmp=SCRATCH[len(groups):]
    make=[g for f,group in zip(flags,groups) for g in chain(group,f,tmp)]
    return make+chain(flags,target,tmp)+make[::-1]

def literal(w):
    with localcontext() as ctx:
        ctx.prec=95
        s = format(Decimal(w)/Decimal(1<<63),'f'); return s if '.' in s else s+'.0'

def compile_tile(L,w,c):
    low=w.bit_length()-1
    assert low<=21 and L%w==0
    masks={s:w for s,w in c.items() if w}
    if not masks:return []
    kids={}
    # Add prefix closure of the trie even when a coefficient rounded to zero.
    for m in masks:
        while m:
            hi=m.bit_length()-1
            p=m^(1<<hi)
            ch=kids.setdefault(p,{})
            if hi in ch:break
            ch[hi]=m
            m=p
    flips=[op('X',i) for i in range(low,22) if not L>>i&1]
    pref=grouped_and(tuple(range(low,22)),FLAG)
    gs=flips+pref
    def emit(m,f,level):
        if m in masks:
            gs.append(f'Z_POW q{f} {literal(masks[m])}')
        for q,c in sorted(kids.get(m,{}).items()):
            t=SCRATCH[level]
            g=op('CCX',f,q,t)
            gs.append(g)
            emit(c,t,level+1)
            gs.append(g)
    emit(0,FLAG,0)
    gs+=pref[::-1]+flips[::-1]
    return gs

def reference(xs):
    rs=[math.isqrt((1<<130)//int(x)) for x in xs.tolist()]
    return np.asarray([((r+1)>>1)&MASK64 for r in rs],dtype=np.uint64),np.asarray([r>>25 for r in rs],dtype=np.uint64)

def decode_phase(sim,j):
    n,d=sim.read_shot_phase(j).as_integer_ratio()
    return (((n<<64)//d+1)>>1)&MASK64

def hx(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def run(out, prefix, rank, prune):
    out.mkdir(parents=True,exist_ok=True)
    kmx=out/'invsqrt_qtt.kmx'
    kmb=out/'invsqrt_qtt.kmb'
    receipt=out/'receipt.json'
    tile_data = []
    ops=Counter()
    min_margin = 1<<64
    max_ratio, w_x = -1.0, 0
    phase_witnesses=[]; count=0
    with kmx.open('w') as f:
        f.write('\n'.join([f'APPEND_TO_REGISTER q{i} r0' for i in range(22)]+['REGISTER r0 "x"'])+'\n')
        for L,w in tiles(prefix):
            cc=retained(L,w,rank,prune)
            gs=compile_tile(L,w,cc)
            if gs:f.write('\n'.join(gs)+'\n')
            ops.update(g.split()[0] for g in gs)
            vals=np.zeros(w,dtype=np.uint64)
            for u,v in cc.items():vals[u]=v
            for i in range(w.bit_length()-1):
                a=vals.reshape(-1,2,1<<i)
                a[:,1,:]+=a[:,0,:]
            hi=min(L+w-1,MAX)
            xs=np.arange(L,hi+1,dtype=np.uint64)
            rs,tol=reference(xs)
            val=vals[:len(xs)]
            err=np.abs((val-rs).view(np.int64)).view(np.uint64)
            assert np.all(err<=tol),(L,w,int(err.max()),int(tol.min()))
            i=int(np.argmax(err/tol))
            if err[i]/tol[i]>max_ratio:
                max_ratio,w_x=float(err[i]/tol[i]),int(xs[i])
            min_margin=min(min_margin,int((tol-err).min()))
            phase_witnesses.extend((int(xs[k]),int(val[k])) for k in sorted({0,len(xs)//2,len(xs)-1,i}))
            count+=len(xs)
            tile_data.append((L,w,len(cc)))
    assert count==MAX
    c=km.Circuit.from_file(kmx,format='kmx')
    c.to_file(kmb,format='kmb')
    a=km.Circuit.from_file(kmb,format='kmb')
    assert c.num_qubits==a.num_qubits and len(c)==len(a)
    tab=dict(phase_witnesses)
    xs=sorted(tab)
    xreg=km.array(list(a.register_data['x']))
    anc=km.array([km.q(i) for i in range(22,a.num_qubits)])
    roundoff_max=0; native_worst=0.0
    stats_summary=Counter()
    native_shots=0
    for start in range(0,len(xs),64):
        rows=xs[start:start+64]
        vals=np.array(rows+[rows[-1]]*(64-len(rows)),dtype=np.uint64)
        bs=((vals[None,:]>>np.arange(22,dtype=np.uint64)[:,None])&1)==1
        sim=km.Simulator(batch_size=64,counting_operations=True,seed=315072)
        sim.write_across_shots(xreg,bs)
        sim.do(a)
        assert np.array_equal(sim.read_across_shots(xreg),bs)
        assert not sim.read_across_shots(anc).any()
        r,t=reference(vals)
        phases=np.array([decode_phase(sim,j) for j in range(64)],dtype=np.uint64)
        ex=np.array([tab[int(q)] for q in vals],dtype=np.uint64)
        ro=np.abs((phases-ex).view(np.int64)).view(np.uint64)
        assert not np.any(ro),(int(ro.max()),rows)
        roundoff_max=max(roundoff_max,int(ro.max()))
        es=np.abs((phases-r).view(np.int64)).view(np.uint64)
        assert not np.any(es>t)
        native_worst=max(native_worst,float((es/t).max()))
        s=sim.operation_statistics()
        stats_summary.update(ccx=int(s.num_toffoli_like),t_like=int(s.num_t_like),
                             rot=int(s.num_z_pow(min_clifford_hierarchy_level=4)))
        native_shots+=64
    mean={key:v/native_shots for key,v in stats_summary.items()}
    assert mean['ccx']==ops['CCX']
    assert mean['rot']<=ops['Z_POW']
    eps=math.pi*min_margin/MOD/mean['rot']
    equiv=mean['ccx']+(mean['t_like']+mean['rot']*(.56*math.log2(1/eps)+5.3))/4
    result={
      'status':'research_only_not_adopted','scope':'full 22-bit inverse sqrt phase tape',
      'kmx_sha256':hx(kmx),'kmb_sha256':hx(kmb),'kmb_bytes':kmb.stat().st_size,
      'rank_per_tile':rank,'prefix_bits_after_msb':prefix,'prune_tolerance_fraction':prune,
      'tiles':len(tile_data),'max_bond_dimension_not_exact_tt_rank':rank,
      'quantum_width':a.num_qubits,'num_ops':len(a),'op_histogram':dict(ops),
      'integer_phase_model_valid_inputs':count,'integer_phase_model_errors':0,
      'integer_phase_model_worst_error_over_tolerance':max_ratio,'integer_phase_model_worst_x':w_x,
      'integer_phase_model_min_margin_uint64_turns':min_margin,
      'native_distinct_inputs':len(xs),'native_shots_including_padding':native_shots,
      'native_value_phase_ancilla_errors':0,'native_max_phase_diff_against_integer_model':roundoff_max,
      'native_worst_error_over_tolerance':native_worst,
      'native_executed_mean_counts':mean,
      'analytic_cost_from_native_counts_and_integer_margin_NOT_official':a.num_qubits*equiv,
      'official_run':False,'measurements':0,
      'tile_terms':tile_data,
    }
    receipt.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='tile_terms'},indent=2),flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,default=Path('out'))
    ap.add_argument('--prefix',type=int,default=3)
    ap.add_argument('--rank',type=int,default=4)
    ap.add_argument('--prune',type=float,default=.42)
    run(**vars(ap.parse_args()))
