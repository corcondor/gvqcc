"""Exact necessary-condition certificates for dirty-output two-step paths.

If the required first product is outside the complete quadratic closure of
the preserved control space modulo the target span, no choice of its two
affine factors can work. This only certifies the specified chart/path.
"""
from pathlib import Path
import argparse, importlib, sys, os, json, time
from pin_inputs import pin


def main():
    ap=argparse.ArgumentParser();ap.add_argument('donor',type=Path);ap.add_argument('out',type=Path)
    ap.add_argument('--bank',type=int,default=2);ap.add_argument('--triangles',type=int,default=3)
    args=ap.parse_args();donor=args.donor.resolve();out=args.out.resolve();out.mkdir(parents=True,exist_ok=True)
    pin(donor/'phase_bridge_final')
    sys.path.insert(0,str(donor));os.chdir(donor);core=importlib.import_module('core');B,lin,FULL=core.Basis,core.lin,core.FULL
    def kernel(cols):
        basis=B();ids=[];ns=[]
        for j,v in enumerate(cols):
            rem,c=basis.proj(v)
            if rem:basis.add(v);ids.append(j)
            else:ns.append((1<<j)^lin([1<<i for i in ids],c))
        return ns
    c,cut,end,entry,ps,ex,ds,tr=core.direct(args.bank);W=B([FULL]+ex);records=[];started=time.monotonic()
    for tri in tr[:args.triangles]:
        initial=ex.copy()
        for j in tri:
            p=ps[j][3];m=ds[j]
            while m:
                h=m&-m;initial[h.bit_length()-1]^=p;m^=h
        V=B([FULL]+initial);I=B(lin(V.v,m) for m in kernel([W.red(v) for v in V.v]));extension=B(I.v);lost=[]
        for v in V.v:
            if extension.add(v):lost.append(v)
        if len(lost)!=2:continue
        for v1,v2 in [(lost[0],lost[1]),(lost[1],lost[0]),(lost[0]^lost[1],lost[0]),(lost[0],lost[0]^lost[1]),(lost[1],lost[0]^lost[1]),(lost[0]^lost[1],lost[1])]:
            C=B(I.v+[v2]);T=B(W.v+[v2]);features=T.v+[x&y for j,x in enumerate(C.v) for y in C.v[:j]];Q=B(features);rem=Q.red(v1)
            rec=dict(bank=args.bank,triangle=list(tri),control_rank=len(C),target_span_rank=len(T),quadratic_rank=len(Q),necessary_condition=rem==0)
            if rem:
                f=rem&-rem
                for p,(v,_) in sorted(Q.b.items()):
                    if (f&v).bit_count()&1:f^=1<<p
                assert (f&v1).bit_count()&1 and all(not ((f&v).bit_count()&1) for v in features)
                rec.update(parity_certificate=hex(f),target=hex(v1),preserved_lost=hex(v2),certificate_rows=f.bit_count(),all_features_independently_checked=len(features))
            records.append(rec);print(json.dumps({k:v for k,v in rec.items() if k not in ('parity_certificate','target','preserved_lost')}),flush=True)
    (out/f'quadratic_bound{args.bank}.json').write_text(json.dumps(dict(records=records,seconds=time.monotonic()-started,universal_lower_bound=False,actual_paid_reduction=0),indent=2)+'\n')


if __name__=='__main__':main()
