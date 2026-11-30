"""Search three-to-two sequential products using unchanged dirty outputs.

The source donor restricts factors to its invariant input chart. Here other
completed output coordinates are also eligible controls, and each of the
two products may change the available nonlinear basis. All value equations
are checked on the complete 2438-row reachable support.
"""
from pathlib import Path
import argparse, importlib, os, sys, json, time
from itertools import combinations
from pin_inputs import pin


def main():
    ap=argparse.ArgumentParser();ap.add_argument('donor',type=Path);ap.add_argument('out',type=Path)
    ap.add_argument('--banks',type=int,nargs='+',default=[2,3,4,6,8,9,10,12,13,14]);ap.add_argument('--seconds',type=float,default=30)
    args=ap.parse_args();donor=args.donor.resolve();out=args.out.resolve();out.mkdir(parents=True,exist_ok=True)
    pin(donor/'phase_bridge_final')
    sys.path.insert(0,str(donor));os.chdir(donor)
    core=importlib.import_module('core');Basis,lin,FULL=core.Basis,core.lin,core.FULL

    def kernel(cols):
        B=Basis();ids=[];null=[]
        for i,v in enumerate(cols):
            rem,co=B.proj(v)
            if rem:B.add(v);ids.append(i)
            else:null.append((1<<i)^lin([1<<j for j in ids],co))
        return null
    def meet(V,W):return Basis(lin(V.v,m) for m in kernel([W.red(v) for v in V.v]))
    def solve_fixed(a,C,T,target):
        values=[T.red(a&v) for v in C.v];B=Basis();ids=[];null=[]
        for i,v in enumerate(values):
            rem,co=B.proj(v)
            if rem:B.add(v);ids.append(i)
            else:null.append((1<<i)^lin([1<<j for j in ids],co))
        rem,co=B.proj(T.red(target))
        if rem:return []
        b0=lin([C.v[i] for i in ids],co)
        # Only distinct resulting first-product spaces need be explored.
        Q=Basis(C.v);new=[];alts=[]
        for m in null:
            b=lin(C.v,m);v=Q.red(a&b)
            if v and Basis([z[0] for z in new]).add(v):new.append((v,b))
        assert len(new)<=3
        for mask in range(1<<len(new)):
            b=b0^lin([z[1] for z in new],mask)
            assert not T.red(target^(a&b))
            alts.append(b)
        return alts
    receipts=[]
    for k in args.banks:
        start=time.monotonic();c,cut,end,entry,ps,ex,ds,tr=core.direct(k);W=Basis([FULL]+ex)
        count=0;first_checks=0;second_checks=0;first_hits=0;complete=True
        for tri in tr:
            if time.monotonic()-start>args.seconds:complete=False;break
            initial=ex.copy()
            for j in tri:
                p=ps[j][3];mask=ds[j]
                while mask:
                    t=mask&-mask;initial[t.bit_length()-1]^=p;mask^=t
            V=Basis([FULL]+initial);I=meet(V,W)
            if len(V)!=len(W) or len(V)-len(I)!=2:continue
            extension=Basis(I.v);lost=[]
            for v in V.v:
                if extension.add(v):lost.append(v)
            assert len(lost)==2
            count+=1
            for v1,v2 in [(lost[0],lost[1]),(lost[1],lost[0]),(lost[0]^lost[1],lost[0]),(lost[0],lost[0]^lost[1]),(lost[1],lost[0]^lost[1]),(lost[0]^lost[1],lost[1])]:
                C=Basis(I.v+[v2]);T=Basis(W.v+[v2]);assert len(C)==len(V)-1
                seeds=list(dict.fromkeys([v for v in initial if not C.red(v)]+C.v+[v for j in tri for v in ps[j][1:3] if not C.red(v)]))
                for a in seeds:
                    if time.monotonic()-start>args.seconds:complete=False;break
                    if a in (0,FULL):continue
                    first_checks+=1
                    for b in solve_fixed(a,C,T,v1):
                        p=v1^(a&b);M=Basis(C.v+[p])
                        if len(M)!=len(V):continue
                        J=meet(M,W)
                        if len(M)-len(J)!=1:continue
                        first_hits+=1
                        for x in J.v:
                            if x in (0,FULL):continue
                            second_checks+=1
                            bs=solve_fixed(x,J,W,v2)
                            if not bs:continue
                            y=bs[0];q=v2^(x&y);assert not W.red(q)
                            assert len(Basis(J.v+[q]))==len(W)
                            hit=dict(bank=k,triangle=list(tri),cut=cut,end=end,old_products=3,new_products=2,source=[hex(v) for v in initial],final=[hex(v) for v in ex],intersection=[hex(v) for v in I.v],second_intersection=[hex(v) for v in J.v],lost=[hex(v1),hex(v2)],new_values=[hex(p),hex(q)],factors=[[hex(a),hex(b)],[hex(x),hex(y)]],all_2438_rows_checked=True,physical_circuit_compiled=False)
                            (out/f'dirty_hit{k}.json').write_text(json.dumps(hit,indent=2)+'\n');print(json.dumps({key:val for key,val in hit.items() if key not in ('source','final','intersection','lost','new_values','factors')}),flush=True);return
                if not complete:break
            if not complete:break
        rec=dict(bank=k,triangles=len(tr),eligible=count,first_factor_checks=first_checks,first_steps=first_hits,second_factor_checks=second_checks,complete=complete,seconds=time.monotonic()-start,actual_paid_reduction=0)
        receipts.append(rec);print(json.dumps(rec),flush=True);(out/'dirty_receipt.json').write_text(json.dumps(receipts,indent=2)+'\n')


if __name__=='__main__':main()
