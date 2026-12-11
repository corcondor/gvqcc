"""Try adjacent truncation schedules and refit each across the whole domain."""

from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
import json
import math
import os
from pathlib import Path
import re
import subprocess

from mixed_radix import build,weights_for


def fit_one(fitter,r,skips,output):
    stem="".join(map(str,r))+"-skip-"+"-".join(map(str,skips))
    env={**os.environ,"GVQCC_MIXED_RADICES":"".join(map(str,r)),
         "GVQCC_MIXED_SKIP":",".join(map(str,skips)),"GVQCC_MIXED_BIAS":"0"}
    fit=subprocess.run([str(fitter),"30","18","10","38","40","40","2","3","3","3"],
                       env=env,capture_output=True,text=True,check=True)
    (output/(stem+".json")).write_text(fit.stdout,encoding="ascii")
    m=re.search(r"bad=(\d+) ratio=([0-9.]+)",fit.stderr)
    return dict(stem=stem,radices=r,skips=skips,bad=int(m[1]),ratio=float(m[2]),fit_log=fit.stderr)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("fitter",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("radices",nargs="+")
    args=parser.parse_args()
    directory=args.output
    directory.mkdir(parents=True,exist_ok=True)
    jobs=[]
    for text in args.radices:
        r=tuple(map(int,text))
        base=[max(0,11-(w.bit_length()-1)) for w in weights_for(r)]
        for i in range(len(r)):
            if base[i]>0 or weights_for(r)[i]<5000:
                new=base.copy()
                new[i]+=1
                jobs.append((r,tuple(new)))
        # Trade one bit of finer truncation at a high-weight cut for
        # two fewer partial-product rotations on separate low digits.
        for pivot in range(2,min(9,len(r))):
            if not base[pivot]:
                continue
            new=base.copy()
            new[pivot]-=1
            new[0]+=1
            new[1]+=1
            jobs.append((r,tuple(new)))
    with ThreadPoolExecutor(max_workers=4) as pool:
        results=list(pool.map(lambda j:fit_one(args.fitter,*j,directory),jobs))
    def key(row):
        r=row["radices"]
        old=sum(max(0,11-(w.bit_length()-1)) for w in weights_for(r))
        return row["bad"], -115*math.log2(max(.001,1-row["ratio"])) - 8*(sum(row["skips"])-old)
    results.sort(key=key)
    (directory/"search.json").write_text(json.dumps(results,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(dict(evaluated=len(results),qualified=sum(row["bad"]==0 for row in results))),flush=True)
    for row in [res for res in results if res["bad"]==0][:5]:
        name=row["stem"]
        input_table=json.loads((directory/(name+".json")).read_text())
        meta=build(input_table,row["radices"],row["skips"],directory/(name+".kmb"),compress_digits=True)
        (directory/(name+".build.json")).write_text(json.dumps(meta,indent=2)+"\n",encoding="utf-8")
        print(json.dumps({k:meta[k] for k in ("paid","sha256","skips")}
                         | {"name":name,"z_pow":meta["histogram"]["Z_POW"]}),flush=True)


if __name__=="__main__":
    main()
