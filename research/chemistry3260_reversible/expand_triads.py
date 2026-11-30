"""Expand the donor's four-control first-factor search to all six controls.

The donor only searches each pair's own controls. A third product can supply
additional first-factor directions, while the second factor is still solved
over the entire invariant physical chart. All equations use all 2438 rows.
No circuit saving is asserted by this algebraic search.
"""
from pathlib import Path
import argparse, importlib, json, os, sys, time, hashlib
from itertools import combinations
from collections import defaultdict
from pin_inputs import pin


def main():
    ap=argparse.ArgumentParser();ap.add_argument('donor',type=Path);ap.add_argument('out',type=Path)
    ap.add_argument('--banks',type=int,nargs='+',default=[2,3,4,6,8,9,10,12,13,14])
    ap.add_argument('--seconds',type=float,default=60);ap.add_argument('--global-left',action='store_true')
    args=ap.parse_args();donor=args.donor.resolve();out=args.out.resolve();out.mkdir(parents=True,exist_ok=True)
    pin(donor/'phase_bridge_final')
    sys.path.insert(0,str(donor));os.chdir(donor)
    core=importlib.import_module('core');chart=importlib.import_module('chart_extra')
    Basis,FULL,lin=core.Basis,core.FULL,core.lin
    all_records=[]
    for k in args.banks:
        started=time.monotonic()
        c,cut,end,entry,ps,ex,ds,D,I,cb,terms,cand,E,extra,s,out_vars=chart.run(k)
        prod=[p for _,a,b,p in ps];dic={v:i for i,v in ds.items()};tri=[]
        for i,j in combinations(range(len(ps)),2):
            h=dic.get(ds[i]^ds[j])
            if h is not None and h>j:tri.append((i,j,h))
        goals={pair:E.red(prod[pair[0]]^prod[pair[1]]) for tr in tri for pair in combinations(tr,2)}
        jobs=defaultdict(set)
        for tr in tri:
            B=Basis([FULL]+[v for j in tr for v in ps[j][1:3]])
            for m in range(1,1<<(len(B)-1)):
                a=lin(B.v[1:],m);a=min(a,a^FULL)
                for pair in combinations(tr,2):jobs[a].add(pair)
        if args.global_left:
            lefts=list(E.v)+[v for _,a,b,_ in ps for v in (a,b)]
            for a in lefts:
                a=min(a,a^FULL)
                if a not in (0,FULL):jobs[a].update(goals)
        hits={};tests=0;checks=0;complete=True
        # Process the first factors that provide the most pair equations first.
        for a,pairs in sorted(jobs.items(),key=lambda z:-len(z[1])):
            if time.monotonic()-started>args.seconds:complete=False;break
            if a in (0,FULL):continue
            B=Basis();ids=[]
            for j,b in enumerate(E.v):
                if B.add(E.red(a&b)):ids.append(j)
            tests+=1
            for pair in pairs:
                if pair in hits:continue
                rem,coeff=B.proj(goals[pair]);checks+=1
                if not rem:
                    b=lin([E.v[j] for j in ids],coeff)
                    assert not E.red((a&b)^prod[pair[0]]^prod[pair[1]])
                    hits[pair]=(a,b)
                    print(json.dumps(dict(bank=k,pair=pair,exact=True,left_tested=tests)),flush=True)
            for tr in tri:
                good=[p for p in combinations(tr,2) if p in hits]
                if len(good)>=2:
                    rec=dict(bank=k,triangle=list(tr),pairs=[list(p) for p in good[:2]],factors=[[hex(x) for x in hits[p]] for p in good[:2]],cut=cut,end=end,old_products=3,new_products=2,all_2438_rows_checked=True,physical_circuit_compiled=False)
                    (out/f'triad_hit_{k}.json').write_text(json.dumps(rec,indent=2)+'\n')
                    print(json.dumps(rec),flush=True)
                    return
        rec=dict(bank=k,triangles=len(tri),pair_targets=len(goals),first_factors=len(jobs),tested_first_factors=tests,exact_pair_checks=checks,pair_hits=[list(p) for p in hits],complete=complete,seconds=time.monotonic()-started,source_kmb_sha256=hashlib.sha256((core.P/f'angle_k_{k}.kmb').read_bytes()).hexdigest(),actual_paid_reduction=0)
        all_records.append(rec);print(json.dumps(rec),flush=True)
        (out/'expanded_triads.json').write_text(json.dumps(all_records,indent=2)+'\n')


if __name__=='__main__':main()
