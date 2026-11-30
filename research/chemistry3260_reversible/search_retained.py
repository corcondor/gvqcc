"""Exact cared-state product synthesis with retained input information.

For a fixed first factor a, the equation a*b in span(V,W) is LINEAR in
the second factor b. We solve that equation exactly rather than sample b.
Any acceptance still requires physical allocation and measurement-phase
repayment; this file records algebraic candidates, never a paid improvement.
"""
from pathlib import Path
import argparse, json, time
import reachable as km
from search_reversible import basis, reduce, advance


def nullspace(values):
    piv={};out=[]
    for i,v in enumerate(values):
        coeff=1<<i
        while v:
            p=v.bit_length()-1
            if p in piv:v^=piv[p][0];coeff^=piv[p][1]
            else:piv[p]=(v,coeff);break
        if not v:out.append(coeff)
    return out


def combo(coeff,vs):
    out=0
    for i in km.bits(coeff):out^=vs[i]
    return out


def intersection(V,W):
    vs=list(V.values())
    return basis([combo(cert,vs) for cert in nullspace([reduce(v,W) for v in vs])])


def solve_product(V, W, seeds, pair_depth):
    T=basis(list(V.values())+list(W.values()));vb=list(V.values())
    # constants are redundant: (a+1)*b differs from a*b by b in V.
    unique=list(dict.fromkeys(v for v in seeds if v))
    for a in unique:
        products=[a&v for v in vb]
        for cert in nullspace([reduce(v,T) for v in products]):
            bv=combo(cert,vb);p=a&bv
            if reduce(p,V):return a,bv,p
    if pair_depth:
        for i,x in enumerate(unique):
            for y in unique[:i]:
                a=x^y;products=[a&v for v in vb]
                for cert in nullspace([reduce(v,T) for v in products]):
                    bv=combo(cert,vb);p=a&bv
                    if reduce(p,V):return a,bv,p
    return None


def main():
    ap=argparse.ArgumentParser();ap.add_argument('source',type=Path);ap.add_argument('out',type=Path)
    ap.add_argument('--max-products',type=int,default=24);ap.add_argument('--pair-depth',type=int,default=0)
    ap.add_argument('--quotient',action='store_true')
    ap.add_argument('--max-candidates',type=int,default=100000);args=ap.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    N=1219;rows=2*N;ones=(1<<rows)-1;started=time.monotonic()
    circuits=[km.read(args.source/f'angle_k_{k}.kmb') for k in range(15)]
    selection=circuits[0]['regs']['selection'];word=sum((circuits[0]['regs'][f'word_{j}'] for j in range(5)),[])
    addr=[sum(((i>>j)&1)<<i for i in range(N)) for j in range(11)]
    q=[0]*128
    for i,v in zip(selection,addr):q[i]=v
    batches=[]
    for c in circuits:q,*_=km.simulate(c,q,N);batches.append([q[i] for i in word])
    windows=[];blocked_width=[];zero_needed=[]
    for k,c in enumerate(circuits):
        q=[0]*128
        for i,v in zip(selection,addr):q[i]=v|(v<<N)
        for i,a,b in zip(word,batches[k-1] if k else [0]*35,batches[k]):q[i]=a|(b<<N)
        starts=[];debt=0;paid_at=0
        for at,g in enumerate(c['gates']):
            op,a,b,t,bit,cond=g;base=op&127
            # Endpoints have no outstanding coefficient of the previous HMR
            # coin. Thus the original intervening measurement map has identity
            # phase on the exact reachable support, not merely sampled phase.
            endpoint=base in (49,80) and debt==0
            if not endpoint:
                if base==49:paid_at+=1
                if base in (0,16,32,48):
                    value=ones if base==0 else q[a] if base==16 else q[a]&q[b] if base==32 else q[a]&q[b]&q[t]
                    assert op&128 and cond==0
                    debt^=value
                else:advance(q,g,ones)
                continue
            W=basis([ones]+q)
            for start,initial,first_paid in starts:
                products=paid_at-first_paid
                if products<2:continue
                if products>args.max_products:continue
                V=basis([ones]+initial);T=basis(list(V.values())+list(W.values()))
                needed=len(T)-len(V)
                if needed<products and len(blocked_width)<20:
                    blocked_width.append(dict(bank=k,start=start,end=at,products=products,needed=needed,rank=len(V),finalrank=len(W)))
                if needed==0 and products>=2 and len(zero_needed)<20:
                    zero_needed.append(dict(bank=k,start=start,end=at,products=products,rank=len(V)))
                if 0<needed<products and (args.quotient or len(V)+needed<=129):
                    windows.append(dict(bank=k,start=start,end=at,products=products,needed=needed,initial=initial,final=q.copy(),rank=len(V),finalrank=len(W)))
            if base==49:
                starts.append((at,q.copy(),paid_at));paid_at+=1
                starts=[s for s in starts if paid_at-s[2]<=args.max_products]
            elif base==80:debt=q[a]
            advance(q,g,ones)
        print(json.dumps(dict(scanned_bank=k,candidates=len(windows),deficit_examples=blocked_width[:3],zero_needed=zero_needed[:2])),flush=True)
    # Try the smallest exact boundary deficits first, without repeating identical
    # function-space problems that merely differ by linear surrounding gates.
    windows.sort(key=lambda x:(x['needed'],x['products'],x['bank'],x['start']))
    done=set();attempts=[];hits=[]
    for w in windows:
        originalV=basis([ones]+w['initial']);W=basis([ones]+w['final'])
        V=intersection(originalV,W) if args.quotient else originalV
        key=(tuple(sorted(V.items())),tuple(sorted(W.items())))
        if key in done:continue
        done.add(key);seeds=[v for v in w['initial']+w['final'] if not reduce(v,V)]+list(V.values());synth=[]
        for _ in range(w['needed']):
            found=solve_product(V,W,seeds,args.pair_depth)
            if not found:break
            a,b,p=found;synth.append([a,b,p]);seeds.append(p);V=basis(list(V.values())+[p])
        all_values=all(not reduce(v,V) for v in W.values())
        rec={k:v for k,v in w.items() if k not in ('initial','final')}
        rec.update(synthesized=len(synth),value_span_reached=all_values)
        attempts.append(rec)
        if all_values:
            # The final basis must repay every source-direction measurement.
            # Quadratic witnesses are exact on all 2438 rows, not sample fits.
            failures=[];phase=[]
            for v in originalV.values():
                if reduce(v,W):
                    witness=km.quadratic(v,w['final'],ones)
                    if witness is None:failures.append(v)
                    else:phase.append(witness)
            rec['phase_failures']=len(failures)
            hit={**rec,'quotient':args.quotient,'initial':[hex(v) for v in w['initial']],'final':[hex(v) for v in w['final']],'intersection':[hex(v) for v in intersection(originalV,W).values()],'synth':[[hex(v) for v in row] for row in synth],'phase_witnesses':phase}
            hits.append(hit);(args.out/'retained_hits.json').write_text(json.dumps(hits,indent=2)+'\n')
            print(json.dumps(rec),flush=True)
        elif len(attempts)%25==0:print(json.dumps(dict(attempts=len(attempts),last=rec,seconds=time.monotonic()-started)),flush=True)
        if len(attempts)>=args.max_candidates:break
        if hits and hits[-1].get('phase_failures')==0:break
    result=dict(windows=len(windows),attempts=attempts,hits=hits,seconds=time.monotonic()-started,actual_paid_reduction=0,official_validation=False)
    (args.out/'retained.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(done=True,attempts=len(attempts),hits=len(hits),seconds=result['seconds'])),flush=True)


if __name__=='__main__':main()
