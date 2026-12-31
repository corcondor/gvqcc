"""Finite pair-move diagnostics for FeMoCo. No circuit score is inferred."""
import argparse
import hashlib
import json
from pathlib import Path
import time
import numpy as np
from dfthcsos.scoreinfra import dfthc_math as m, reference as ref

I,J=np.tril_indices(76)
A=np.where(I==J,1.,np.sqrt(2.))
def pack(v):
    return (v[...,I]*v[...,J])*A
def symmetric(x):
    b=np.empty((*x.shape[:-1],76,76))
    b[...,I,J]=b[...,J,I]=x/A
    return b
def decode(words,edges):
    v=m.reconstruct_u_vectors(words/64,edges)
    return v/np.linalg.norm(v,axis=1,keepdims=True)
def reference():
    data=ref.load_reference(ref.check_fcidump())
    shifts=ref.load_fixed_shifts()
    S=m.symmetric_from_lower(shifts["Hsym_lower"],76).astype(float)
    beta=float(shifts["H1_I"])-.5*np.trace(S)
    identity=(I==J).astype(float)
    packed=S[I,J]*A
    F=data['tei'][I[:,None],J[:,None],I[None],J[None]]*A[:,None]*A[None]
    F+=.5*(np.outer(packed,identity)+np.outer(identity,packed))
    return data,S,beta,F
def prepare(source,refs):
    params=dict(np.load(source))
    words=params['angle_words'][76:]
    W=params['W']
    edges=params['tree_edges']
    U=decode(words,edges).reshape(9,127,76)
    D=pack(U)
    X=W.transpose(0,2,1)@D
    Z=X.reshape(-1,len(A))
    E=Z.T@Z-refs[3]
    inv=np.linalg.inv(D@D.transpose(0,2,1))
    ax=W@X
    a2=np.sum(ax**2,axis=2)
    n=np.sum(W**2,axis=2)
    z=ax@E
    T=symmetric(z-(z@D.transpose(0,2,1)@inv)@D)
    # ||E||_2 <= ||E E^T||_F^(1/2).
    ub=np.sqrt(np.linalg.norm(E@E.T))
    return dict(words=words,edges=edges,U=U,D=D,E=E,inv=inv,W=W,ax=ax,a2=a2,n=n,T=T,ub=ub)


# The first 150 moves change one entry. Next, both signs at both positions.
def moves():
    changes=[]
    for i in range(75):
        for di in (1,-1):
            changes.append((i,di,0,0))
    for i in range(75):
        for j in range(i+1,75):
            for di in (1,-1):
                for dj in (1,-1):
                    changes.append((i,di,j,dj))
    return np.array(changes,dtype=int)
M=moves()
def trial_words(w,ids):
    act=M[ids]
    v=np.broadcast_to(w,(len(act),75)).copy()
    row=np.arange(len(v))
    v[row,act[:,0]]+=act[:,1]
    v[row,act[:,2]]+=act[:,3]
    return v%128

def project(seed,U,inv,col):
    G=(seed@U.T)**2
    B=G@inv
    s=B[:,col].copy()
    if np.min(abs(s)) < 1.e-9:
        raise RuntimeError("Near-singular replacement")
    return G,B,s

def initial(h,row):
    g,b=divmod(row,127)
    U=h['U'][g]
    v=decode(trial_words(h['words'][row],slice(None)),h['edges'])
    mat=h['inv'][g]
    G,B,s=project(v,U,mat,b)
    dg=np.einsum('ij,ij->i',v@h['T'][g,b],v)/s
    vv=np.maximum(0.,1.-np.einsum('ij,ij->i',B,G))/s**2
    val=4*dg+2*h['a2'][g,b]*vv+(h['n'][g,b]*vv)**2
    old=np.argsort(val[:150].reshape(75,2).min(1),kind='stable')[:2]
    i,j=sorted(old)
    sign=np.argmin(val[:150].reshape(75,2),axis=1)
    k=150+4*((149-i)*i//2+j-i-1)+2*sign[i]+sign[j]
    assert (M[k,0],M[k,2])==(i,j)
    best=np.argsort(val[150:],kind='stable')[:16]+150
    return np.r_[k,best],val,val-2*h['n'][g,b]*vv*h['ub']

def exact_delta(h,row,ids):
    g,b=divmod(row,127)
    v=decode(trial_words(h['words'][row],ids),h['edges'])
    _,B,s=project(v,h['U'][g],h['inv'][g],b)
    d=(pack(v)-B@h['D'][g])/s[:,None]
    a=h['ax'][g,b]
    n=h['n'][g,b]
    r=a[None]+.5*n*d
    # Delta of the residual P = d r^T + r d^T, full Frobenius square.
    dot=lambda x,y:np.einsum('ij,ij->i',x,y)
    actual=4*dot(d@h['E'],r)+2*dot(d,d)*dot(r,r)+2*dot(d,r)**2
    return actual

def rowtest(row):
    ids,est,lower=initial(H,row)
    keep=np.r_[np.arange(150),ids]
    full=exact_delta(H,row,keep)
    single=int(np.argmin(full[:150]))
    best=int(np.argmin(full[150:]))+150
    # Any unscored contender capable of a further improvement?
    marked=lower < min(0.,full[single],full[best])-1.e-12
    marked[keep]=False
    other=np.flatnonzero(marked)
    if len(other):
        scores=exact_delta(H,row,other)
        keep=np.r_[keep,other]
        full=np.r_[full,scores]
        best=int(np.argmin(full[150:]))+150
    winner=keep[best]
    i,si,j,sj=M[winner]
    si_d=full[2*i+int(si<0)]
    sj_d=full[2*j+int(sj<0)]
    def rec(k):
        return [int(keep[k]),float(full[k])]
    return dict(row=row,single=rec(single),old=rec(150),best=rec(best),
                constituents=[float(si_d),float(sj_d)],approx=float(est[winner]),extra=len(other),
                old_approx=float(est[ids[0]]),chosen_positions=[int(i),int(j)])


def scan(source,refs,rows,workers,log):
    import multiprocessing as mp
    global H
    H=prepare(source,refs)
    print('start',source, float(np.linalg.norm(H['E'])),H['ub'],flush=True)
    start=time.time()
    with mp.get_context('fork').Pool(workers) as pool, Path(log).open('w') as out:
        for i,a in enumerate(pool.imap(rowtest,rows,chunksize=1)):
            print(json.dumps(a,separators=(',',':')),file=out,flush=True)
            if i%40==0:
                print(i,round(time.time()-start,2),a['row'],a['best'],a['extra'],flush=True)
    print('done',source, round(time.time()-start,2),flush=True)


TOL=1.e-12
def stronger(t):
    return min(0.,t['old'][1],t['single'][1])-t['best'][1]
def count(results):
    successful=[a for a in results if stronger(a)>TOL]
    return dict(rows=len(results),
                tested_single=150*len(results),
                screened_pair=11100*len(results),
                extra_recomputed=sum(a['extra'] for a in results),
                rows_improved_by_single=sum(a['single'][1]<-TOL for a in results),
                rows_improved_by_top_two=sum(a['old'][1]<-TOL for a in results),
                rows_improved_by_pair=sum(a['best'][1]<-TOL for a in results),
                rows_wider_beats_single_and_top_two=len(successful),
                including_bad_single=sum(max(a['constituents'])>TOL for a in successful),
                including_two_bad_singles=sum(min(a['constituents'])>TOL for a in successful),
                dominant_single=min(a['single'][1] for a in results),
                dominant_top_two=min(a['old'][1] for a in results),
                dominant_pair=min(a['best'][1] for a in results),
                max_single_row_extra=max(stronger(a) for a in results))
def changes(t):
    i,di,j,dj=M[t]
    return [[int(i),int(di)]]+([[int(j),int(dj)]] if dj else [])
def measure(words,w,offsets,edges,refs):
    data,S,beta,_=refs
    return m.evaluate_dfthc_angle_words(words,w,offsets,S,beta,data,brot=7,
                                         tree_edges=edges,energy_upper=ref.UPPER_ENERGY)
def direct(source,refs,h,before,entry):
    """Verify the best local move by replacing the row and reevaluating all tensors."""
    params=dict(np.load(source))
    row=entry['row']
    g,b=divmod(row,127)
    answer=dict(row=row,group=g,position=b,address=row+76,
                extra_over_narrow_squared=stronger(entry),
                single_deltas_of_pair=entry['constituents'])
    W=h['W']
    Z=params['H2_I']-W.sum(1)
    for k in ('single','old','best'):
        idx,delta=entry[k]
        words=params['angle_words'].copy()
        for col,step in changes(idx):
            words[row+76,col]=(words[row+76,col]+step)%128
        vector=decode(words[[row+76]],h['edges'])
        new=pack(vector)[0]
        D=h['D'][g]
        r=np.linalg.solve(D@D.T,D@new)
        den=r[b]
        r[b]-=1
        revised=W.copy()
        revised[g]-=np.outer(r,W[g,b])/den
        # The physical identity offsets are unchanged up to roundoff.
        H2_I=revised.sum(1)+Z
        met=measure(words,revised,H2_I-revised.sum(1),h['edges'],refs)
        check=float(met['error_2']**2-before['error_2']**2)
        assert abs(check-delta)<2.e-13,(check,delta)
        answer[k]=dict(moves=changes(idx),delta_squared=delta,independent_delta_squared=check,metrics=met)
    return answer
def summarize(source,refs,results):
    h=prepare(source,refs)
    results=sorted(results,key=lambda r:r['row'])
    assert len(set(r['row'] for r in results))==len(results)
    W=h['W']
    params=dict(np.load(source))
    m0=measure(params['angle_words'],W,params['H2_I']-W.sum(1),h['edges'],refs)
    assert abs(m0['error_2']-np.linalg.norm(h['E']))<1.e-12
    win=max(results,key=stronger)
    best=min(results,key=lambda a:a['best'][1])
    top=sorted([v for v in results if stronger(v)>TOL],key=stronger,reverse=True)
    return dict(sha256=hashlib.sha256(Path(source).read_bytes()).hexdigest(),
                columns=W.shape[-1],parent=m0,summary=count(results),residual_op_norm_bound=float(h['ub']),
                by_group=[count([v for v in results if v['row']//127==g]) for g in range(9)],
                improved=[dict(row=v['row'],single_change=changes(v['single'][0]),top_two_change=changes(v['old'][0]),
                               better_change=changes(v['best'][0]),squared_gain=stronger(v)) for v in top],
                largest_miss=direct(source,refs,h,m0,win),
                largest_gain=direct(source,refs,h,m0,best))
def main():
    p=argparse.ArgumentParser()
    p.add_argument('source')
    p.add_argument('output')
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('--rows',choices=['all','sample'],default='all')
    args=p.parse_args()
    refs=reference()
    rows=[g*127+b for g in range(9) for b in range(127) if args.rows=='all' or b%7==0]
    trace=Path(args.output).with_suffix('.jsonl')
    scan(args.source,refs,rows,args.workers,trace)
    results=[json.loads(line) for line in trace.read_text().splitlines()]
    summary=summarize(args.source,refs,results)
    Path(args.output).write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':
    main()

