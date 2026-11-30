"""Search actual reachable KMB windows for a single reversible product exchange.

The search allows arbitrary affine factors in the intersection of the input
and output function spaces. A candidate is accepted only after all reachable
rows are checked; a SAT timeout is not an impossibility certificate.
"""
from pathlib import Path
import argparse, hashlib, json, time
import reachable as km


def basis(vectors):
    piv = {}
    for v in vectors:
        while v:
            p = v.bit_length() - 1
            if p in piv:
                v ^= piv[p]
            else:
                piv[p] = v
                break
    return piv


def reduce(v, piv):
    for p in sorted(piv, reverse=True):
        if (v >> p) & 1:
            v ^= piv[p]
    return v


def advance(q, g, ones):
    op,a,b,t,bit,cond = g
    base = op & 127
    if base == 17: q[a] ^= ones
    elif base == 33: q[b] ^= q[a]
    elif base == 34: q[a],q[b] = q[b],q[a]
    elif base == 49: q[t] ^= q[a] & q[b]
    elif base == 80: q[a] = 0
    elif base not in (0,16,32,48): raise ValueError(g)


def xor_bool(xs, z3):
    out = z3.BoolVal(False)
    for x in xs: out = z3.Xor(out, x)
    return out


def factor_exchange(I, W, lost, rows, seconds):
    import z3
    started = time.monotonic()
    ones = (1 << rows) - 1
    # Complementing a factor changes its product by an element of I, which
    # is already contained in W. Therefore factors may vanish on row zero.
    ib = list(basis([v ^ (ones if v & 1 else 0) for v in I]).values())
    wb = list(W.values())
    a = [z3.Bool(f'a{i}') for i in range(len(ib))]
    b = [z3.Bool(f'b{i}') for i in range(len(ib))]
    c = [z3.Bool(f'c{i}') for i in range(len(wb))]
    solver = z3.Solver()
    solver.add(z3.Or(a), z3.Or(b), z3.Or([z3.Xor(x,y) for x,y in zip(a,b)]))
    checked=set()
    def constrain(row):
        aa=xor_bool([x for x,v in zip(a,ib) if (v>>row)&1],z3)
        bb=xor_bool([x for x,v in zip(b,ib) if (v>>row)&1],z3)
        cc=xor_bool([x for x,v in zip(c,wb) if (v>>row)&1],z3)
        solver.add(z3.And(aa,bb)==z3.Xor(z3.BoolVal(bool((lost>>row)&1)),cc))
        checked.add(row)
    for row in range(min(rows,48)): constrain(row)
    rounds=0
    while time.monotonic()-started < seconds:
        solver.set(timeout=max(1,int(1000*(seconds-(time.monotonic()-started)))))
        status=solver.check(); rounds+=1
        if status!=z3.sat:
            return dict(status=str(status),rounds=rounds,constraints=len(checked),seconds=time.monotonic()-started)
        model=solver.model()
        def value(vs,fs):
            out=0
            for x,v in zip(vs,fs):
                if z3.is_true(model.eval(x,model_completion=True)):out^=v
            return out
        av,bv,cv=value(a,ib),value(b,ib),value(c,wb)
        bad=(av&bv)^lost^cv
        if not bad:
            assert not reduce(av,basis(I)) and not reduce(bv,basis(I))
            return dict(status='exact',a=hex(av),b=hex(bv),rounds=rounds,constraints=len(checked),seconds=time.monotonic()-started)
        for row in list(km.bits(bad))[:48]:
            assert row not in checked
            constrain(row)
    return dict(status='timeout',rounds=rounds,constraints=len(checked),seconds=time.monotonic()-started)


def main():
    ap=argparse.ArgumentParser();ap.add_argument('source',type=Path);ap.add_argument('out',type=Path)
    ap.add_argument('--max-products',type=int,default=12);ap.add_argument('--seconds',type=float,default=3)
    args=ap.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    N=1219;rows=2*N;ones=(1<<rows)-1
    pin=hashlib.sha256((args.source/'submission.npz').read_bytes()).hexdigest()
    assert pin=='dcc713f35fcbe66ea80225b81363a8801893a9dbbf1ebf52f89b1b6ebfd06988'
    circuits=[km.read(args.source/f'angle_k_{k}.kmb') for k in range(15)]
    selection=circuits[0]['regs']['selection'];word=sum((circuits[0]['regs'][f'word_{j}'] for j in range(5)),[])
    addr=[sum(((i>>j)&1)<<i for i in range(N)) for j in range(11)]
    q=[0]*128
    for i,v in zip(selection,addr):q[i]=v
    batches=[]
    for c in circuits:
        q,*_=km.simulate(c,q,N);batches.append([q[i] for i in word])
    records=[];windows=0;profile={};exact=[]
    for k,c in enumerate(circuits):
        q=[0]*128
        for i,v in zip(selection,addr):q[i]=v|(v<<N)
        before=batches[k-1] if k else [0]*35
        for i,a,b in zip(word,before,batches[k]):q[i]=a|(b<<N)
        starts=[];bank_candidates=0
        for at,g in enumerate(c['gates']):
            if g[0] not in (17,33,34,49):
                starts=[];advance(q,g,ones);continue
            if g[0]==49:
                starts.append((at,q.copy(),0));starts=starts[-args.max_products:]
                starts=[(s,v,n+1) for s,v,n in starts]
            advance(q,g,ones)
            if g[0]!=49:continue
            W=basis([ones]+q)
            for start,initial,products in starts:
                if products<2:continue
                windows+=1;V=basis([ones]+initial)
                if len(V)!=len(W):continue
                quotient=[reduce(v,W) for v in V.values()]
                codim=len(basis(quotient));profile[str(codim)]=profile.get(str(codim),0)+1
                if codim!=1:continue
                bank_candidates+=1
                lost=next(v for v,z in zip(V.values(),quotient) if z)
                I=[v if not z else v^lost for v,z in zip(V.values(),quotient)]
                I=list(basis(I).values());assert len(I)==len(V)-1
                result=factor_exchange(I,W,lost,rows,args.seconds)
                rec=dict(bank=k,start=start,end=at+1,products=products,rank=len(V),**result)
                records.append(rec);print(json.dumps(rec if result['status']!='exact' else {x:y for x,y in rec.items() if x not in ('a','b')}),flush=True)
                if result['status']=='exact':
                    rec['initial']=[hex(v) for v in initial];rec['final']=[hex(v) for v in q]
                    rec['intersection']=[hex(v) for v in I];rec['lost']=hex(lost)
                    exact.append(rec)
                    (args.out/'exact.json').write_text(json.dumps(exact,indent=2)+'\n')
        print(json.dumps(dict(bank_done=k,candidates=bank_candidates,windows=windows)),flush=True)
        result=dict(source_npz_sha256=pin,windows=windows,exchange_codimensions=profile,attempts=records,exact=exact,claimed_paid_reduction=0,official_validation=False)
        (args.out/'search.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':main()
