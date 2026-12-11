#!/usr/bin/env python3
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os,subprocess,re,json,math
P=Path("results")
def run(skip):
    label="jointtrim_"+skip
    d=P/label;d.mkdir(exist_ok=True,parents=True)
    env=dict(os.environ,SKIP=skip,RADIX="3333333",FIT="edges",RADIUS="3",FULL="0",
             EXACT_TARGET=str(Path("work/exact_target.bin").resolve()))
    (d/"parameters.txt").write_text("3333333 "+skip+" edges\n")
    (d/"extra.txt").write_text("radius=3 full=0\n")
    with (d/"coefficients.json").open("w") as o,(d/"fit.log").open("w") as l:
        subprocess.run(["work/joint","30","18","10","38","40","40","2","3","3","3"],env=env,stdout=o,stderr=l,check=True)
    m=int(re.search(r"exact modeled min_margin_ticks=(-?\d+)",(d/"fit.log").read_text()).group(1))
    return dict(label=label,skip=skip,model_abs_margin_ticks=m,sum_skip=sum(map(int,skip)))
def main():
    skips=set()
    s=[5,4,2,1,0,0,0]
    for i in range(len(s)):
        for j in (-1,1):
            v=s.copy();v[i]+=j
            if v[i]>=0:skips.add("".join(map(str,v)))
    skips.update("6532100 6421000 5531000 5432000 5431100 5522000 6521000 6431000 5322000 4432000 5413000 5521100".split())
    with ThreadPoolExecutor(max_workers=4) as pool:
        rr=list(pool.map(run,sorted(skips)))
    for row in rr:
        # rank is intentionally a screening estimate, with paid held fixed
        r=821-row["sum_skip"]
        m=row["model_abs_margin_ticks"]-2 # cushion two ticks
        if m>0:row["rotation_model_to_equiv"]=r/4*(.56*math.log2(r*2**64/(math.pi*m))+5.3)
    rr.sort(key=lambda row:row.get("rotation_model_to_equiv",1e99))
    Path("work/sweep_trim.json").write_text(json.dumps(rr,indent=2)+"\n")
    print([(r["skip"],r["model_abs_margin_ticks"],r.get("rotation_model_to_equiv")) for r in rr],flush=True)
if __name__=="__main__":main()
