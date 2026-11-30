"""CEGAR SAT for unrestricted affine first factors in a dirty-output chart.

SAT witnesses are checked on all 2438 rows. UNKNOWN remains UNKNOWN.
"""
from pathlib import Path
import argparse, os, sys, importlib, json
from search_reversible import factor_exchange
from pin_inputs import pin


def main():
    ap=argparse.ArgumentParser();ap.add_argument('donor',type=Path);ap.add_argument('out',type=Path)
    ap.add_argument('--bank',type=int,default=2);ap.add_argument('--seconds',type=float,default=40);args=ap.parse_args()
    if os.environ.get('CHEM3260_XOR_SOLVER')=='1':
        from xor_solver import factor_exchange_xor
        global factor_exchange
        factor_exchange=factor_exchange_xor
    donor=args.donor.resolve();out=args.out.resolve();out.mkdir(parents=True,exist_ok=True);sys.path.insert(0,str(donor));os.chdir(donor)
    pin(donor/'phase_bridge_final')
    core=importlib.import_module('core');B,lin,FULL=core.Basis,core.lin,core.FULL
    def kernel(cols):
        basis=B();ids=[];ns=[]
        for j,v in enumerate(cols):
            rem,c=basis.proj(v)
            if rem:basis.add(v);ids.append(j)
            else:ns.append((1<<j)^lin([1<<i for i in ids],c))
        return ns
    c,cut,end,entry,ps,ex,ds,tri=core.direct(args.bank);W=B([FULL]+ex);tr=tri[0];initial=ex.copy()
    for j in tr:
        p=ps[j][3];m=ds[j]
        while m:
            h=m&-m;initial[h.bit_length()-1]^=p;m^=h
    V=B([FULL]+initial);I=B(lin(V.v,m) for m in kernel([W.red(v) for v in V.v]));extension=B(I.v);lost=[]
    for v in V.v:
        if extension.add(v):lost.append(v)
    assert len(lost)==2
    records=[]
    hyperplanes=[(lost[0],lost[1]),(lost[1],lost[0]),(lost[0],lost[0]^lost[1])]
    if os.environ.get('CHEM3260_FIRST_HYPERPLANE_ONLY')=='1':hyperplanes=hyperplanes[:1]
    for index,(v1,v2) in enumerate(hyperplanes):
        C=B(I.v+[v2]);T=B(W.v+[v2]);result=factor_exchange(C.v,{p:v for p,(v,_) in T.b.items()},v1,2*core.N,args.seconds)
        rec=dict(bank=args.bank,triangle=list(tr),hyperplane=index,control_rank=len(C),target_rank=len(T),**result)
        records.append(rec);print(json.dumps(rec),flush=True)
        (out/f'sat_first{args.bank}.json').write_text(json.dumps(records,indent=2)+'\n')


if __name__=='__main__':main()
