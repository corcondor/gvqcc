"""Compare radix sequences with the full-input coefficient fitter and gate costs."""

from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
import json
import math
import os
from pathlib import Path
import re
import subprocess

from mixed_radix import build,weights_for


BASE = (2,)*6+(3,)*7


def proxy(radices,cut,bias=0):
    weights=weights_for(radices)
    skips=[max(0,cut-(w.bit_length()-1)) for w in weights]
    binary=[max(0,22-s) for r,s in zip(radices,skips,strict=True) if r==2]
    ternary=[max(0,23-s) for r,s in zip(radices,skips,strict=True) if r==3]
    rotations=sum(binary)+sum(ternary)+22*bool(bias)
    paid=sum(binary)+82*math.ceil((len(binary)+bool(bias))/3)+2*sum(ternary)+70*len(ternary)
    return paid+7.85*rotations


def plans(bias=0):
    selected={BASE} if bias==0 else set()
    configs = [(0, 11),(3, 9),(6, 7),(8, 6),(11, 4),(14, 2),(17, 0)]
    if bias:
        target=131062-bias
        configs=[(n2,n3) for n3 in (0,2,4,6,7,8,9,11)
                 for n2 in (max(0,math.ceil(math.log2(target / 3**n3))),)]
    for n2,n3 in configs:
        n=n2+n3
        family=[]
        for ts in combinations(range(n),n3):
            mask=set(ts)
            r=tuple(3 if i in mask else 2 for i in range(n))
            family.append((proxy(r,11,bias),r))
        family.sort()
        # Compare cheapest layouts, both contiguous conventions, and a
        # nearly uniform spacing of the ternary digits.
        selected.update(row[1] for row in family[:5])
        selected.add((2,)*n2+(3,)*n3)
        selected.add((3,)*n3+(2,)*n2)
        layout=tuple(3 if (i+1)*n3//n>i*n3//n else 2 for i in range(n))
        selected.add(layout)
    return sorted(selected,key=lambda r:(proxy(r,11,bias),r))


def fit(fitter,radices,cut,folder,bias):
    name="".join(map(str,radices))+f"-cut{cut}"
    out=folder/(name+".json")
    env={**os.environ,"GVQCC_MIXED_RADICES":"".join(map(str,radices)),
         "GVQCC_MIXED_POW2_CUTOFF":str(cut),"GVQCC_MIXED_BIAS":str(bias)}
    result=subprocess.run([str(fitter),"30","18","10","38","40","40","2","3","3","3"],
                          capture_output=True,text=True,env=env,check=True)
    out.write_text(result.stdout,encoding="ascii")
    match=re.search(r"bad=(\d+) ratio=([0-9.]+)",result.stderr)
    if match is None:
        raise RuntimeError(result.stderr)
    bad,ratio=int(match[1]),float(match[2])
    return dict(radices=radices,cut=cut,name=name,bias=bias,over_tolerance_chart_bound=bad,worst_ratio_bound=ratio,
                relative_core_proxy=proxy(radices,cut,bias),effective_radix=math.prod(radices)**(1/len(radices)),
                capacity=math.prod(radices),fit_log=result.stderr)


def sort_key(record):
    # For one family the fixed costs cancel. Penalize extreme loss of
    # synthesis margin while ranking the candidates for physical emission.
    gap=max(0.001,1-record["worst_ratio_bound"])
    return (record["over_tolerance_chart_bound"],
            record["relative_core_proxy"] - 113*math.log2(gap/0.06))


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("fitter",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--emit",type=int,default=8)
    parser.add_argument("--bias",type=int,default=0)
    parser.add_argument("--compress-digits",action="store_true")
    args=parser.parse_args()
    folder=args.output
    folder.mkdir(parents=True,exist_ok=True)
    schedule=plans(args.bias)
    print(json.dumps({"unique_sequences":len(schedule),"near_e":sorted(set(
        (r.count(2),r.count(3),math.prod(r)**(1/len(r))) for r in schedule),
        key=lambda row:abs(row[2]-math.e))[:3]}),flush=True)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        items=list(pool.map(lambda r:fit(args.fitter,r,11,folder,args.bias),schedule))
        # Truncation is also a variable. Apply both finer and coarser cuts
        # to the best schedule at each composition.
        good={}
        for row in sorted(items,key=sort_key):
            r=row["radices"]
            good.setdefault((r.count(2),r.count(3)),r)
        jobs=[(r,c) for r in good.values() for c in (10,12,13)]
        items.extend(pool.map(lambda pair:fit(args.fitter,*pair,folder,args.bias),jobs))
    items.sort(key=sort_key)
    (folder/"search.json").write_text(json.dumps(items,indent=2)+"\n",encoding="utf-8")
    favored=[]
    for row in items:
        if len(favored)>=args.emit:
            break
        if row["over_tolerance_chart_bound"]!=0 or args.bias==0 and row["radices"]==BASE and row["cut"]==11:
            continue
        favored.append(row)
    near=min((r for r in items if r["over_tolerance_chart_bound"]==0 and r["radices"].count(3)==9),
             key=sort_key,default=None)
    if near is not None and near not in favored:
        favored.append(near)
    for row in favored:
        name=row["name"]
        r=row["radices"]
        skips=[max(0,row["cut"]-(w.bit_length()-1)) for w in weights_for(r)]
        table=json.loads((folder/(name+".json")).read_text())
        result=build(table,r,skips,folder/(name+".kmb"),args.bias,args.compress_digits)
        (folder/(name+".build.json")).write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
        print(json.dumps({"candidate":name,"paid":result["paid"],"z_pow":result["histogram"]["Z_POW"],
                          "effective_radix":row["effective_radix"],"worst_ratio_bound":row["worst_ratio_bound"]}),
              flush=True)


if __name__=="__main__":
    main()
