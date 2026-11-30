"""Three/four-atom simultaneous chart exchanges on the pinned donor.

Unlike two-atom moves, a six/eight dimensional minor is inverted at once.
Incremental objective values are checked against a complete recomputation
before searching. Objective success is only an interpolation witness; it is
not reported as a compiled circuit or paid saving.
"""
from pathlib import Path
import argparse, os, sys, json, random, time, hashlib, math
from itertools import combinations
from collections import Counter
from pin_inputs import pin


def main():
    ap=argparse.ArgumentParser();ap.add_argument('donor',type=Path);ap.add_argument('out',type=Path)
    ap.add_argument('--bank',type=int,default=7);ap.add_argument('--seconds',type=float,default=120)
    ap.add_argument('--arity',type=int,default=3);ap.add_argument('--seed',type=int,default=32601201)
    ap.add_argument('--anneal',action='store_true')
    args=ap.parse_args();donor=args.donor.resolve();out=args.out.resolve();out.mkdir(parents=True,exist_ok=True)
    pin(donor/'phase_bridge_final')
    os.chdir(donor);sys.path.insert(0,str(donor))
    source=(donor/'fast_chart.py').read_text(encoding='utf-8')
    prefix=source.split(' rng=random.Random(62026+k);')[0]
    assert prefix!=source
    prefix=prefix.replace('def main(k,seconds):','def engine(k):')+' return locals()\n'
    ns={};exec(compile(prefix,str(donor/'fast_chart.py')+'::engine','exec'),ns)
    eng=ns['engine'](args.bank);Basis=ns['Basis'];lin=ns['lin'];rng=random.Random(args.seed+args.bank)
    state,score,pool,EV=eng['state'],eng['score'],eng['pool'],eng['EV']
    best_file=out/f'multi_best{args.bank}.json'
    at=[tuple(a) for a in json.loads((best_file if best_file.exists() else donor/f'hill_best{args.bank}.json').read_text())['atoms']]
    cur=state(at);best,best_res=score(cur[2]);best_at=at;current=best
    def projections(at):
        B=Basis(x for a in at for x in a[3:]);assert len(B)==190
        return {z:(B.proj(z[3])[1],B.proj(z[4])[1]) for z in pool}
    def move(st,pr):
        at,v,r=st;n=args.arity
        for attempt in range(8):
            zs=rng.sample(pool,n);cols=[c for z in zs for c in pr[z]]
            if len(Basis(cols))!=2*n:continue
            mask=0
            for c in cols:mask|=c
            ids=[]
            while mask:
                i=((mask&-mask).bit_length()-1)//2;ids.append(i);mask&=~(3<<(2*i))
            rng.shuffle(ids)
            trials=list(combinations(ids[:min(12,len(ids))],n));rng.shuffle(trials)
            for chosen in trials[:100]:
                if any(z==at[i] for z,i in zip(zs,chosen)):continue
                local=[sum(((c>>(2*i))&3)<<(2*j) for j,i in enumerate(chosen)) for c in cols]
                B=Basis(local)
                if len(B)!=2*n:continue
                inv=[B.proj(1<<j)[1] for j in range(2*n)]
                vv=[v[2*i+j] for i in chosen for j in range(2)]
                tt=[lin(vv,sum(((inv[a]>>j)&1)<<a for a in range(2*n))) for j in range(2*n)]
                na=at[:];nv=v[:];changed=set(chosen);mask=0
                for c in cols:mask|=c
                for i,z in zip(chosen,zs):na[i]=z;mask&=~(3<<(2*i))
                while mask:
                    b=mask&-mask;j=b.bit_length()-1
                    nv[j]^=lin(tt,sum(((c>>j)&1)<<a for a,c in enumerate(cols)))
                    changed.add(j//2);mask^=b
                for j,i in enumerate(chosen):nv[2*i:2*i+2]=tt[2*j:2*j+2]
                nr=[f(old,v,at,nv,na,changed) for old,(_,f,_) in zip(r,EV)]
                return na,nv,nr
        return None
    pr=projections(at);checks=0
    while checks<8:
        x=move(cur,pr)
        if x is not None:
            assert x[1:]==state(x[0])[1:];checks+=1
    started=time.monotonic();trials=0;accepted=0;hist=Counter();restarts=0;stale=0
    seen=set();print(json.dumps(dict(bank=args.bank,arity=args.arity,initial=best,validation_checks=checks,pool=len(pool))),flush=True)
    while time.monotonic()-started<args.seconds:
        candidate=move(cur,pr);trials+=1
        if candidate is None:continue
        metric,res=score(candidate[2]);hist[metric]+=1;stale+=1
        if metric>best:
            assert candidate[1:]==state(candidate[0])[1:]
            best=metric;best_at=candidate[0];best_res=res;stale=0
            print(json.dumps(dict(bank=args.bank,trial=trials,best=best,res=res)),flush=True)
            (out/f'multi_best{args.bank}.json').write_text(json.dumps(dict(bank=args.bank,score=best,result=res,atoms=best_at,trials=trials),indent=2)+'\n')
        if metric[0]==3:
            (out/f'multi_three{args.bank}.json').write_text(json.dumps(dict(bank=args.bank,score=metric,result=res,atoms=candidate[0],trials=trials,physical_circuit_compiled=False),indent=2)+'\n')
            break
        key=hash(tuple(candidate[0]))
        probability=.2 if metric==current and key not in seen else .012 if metric[0]==current[0] else .0007
        if args.anneal:
            energy=lambda s:-s[1]+2*(3-s[0])
            temperature=3.0-2.5*((trials%5000)/5000)
            probability=min(1.,math.exp(max(-50.,(energy(current)-energy(metric))/temperature)))
        if (not args.anneal and metric>current) or rng.random()<probability:
            cur=candidate;current=metric;pr=projections(cur[0]);accepted+=1;seen.add(key)
        if stale>=2500:
            cur=state(best_at);current=best;pr=projections(cur[0]);stale=0;restarts+=1
        if trials%2000==0:print(json.dumps(dict(bank=args.bank,trials=trials,best=best,current=current,accepted=accepted,seconds=time.monotonic()-started)),flush=True)
    receipt=dict(bank=args.bank,arity=args.arity,anneal=args.anneal,seed=args.seed+args.bank,trials=trials,accepted=accepted,best=best,best_result=best_res,incremental_checks=checks,seconds=time.monotonic()-started,restarts=restarts,histogram=[dict(score=list(s),count=n) for s,n in hist.items()],engine_sha256=hashlib.sha256(source.encode()).hexdigest(),actual_paid_reduction=0,official_validation=False)
    (out/f'multi_receipt{args.bank}_arity{args.arity}.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt),flush=True)


if __name__=='__main__':main()
