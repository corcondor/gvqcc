#!/usr/bin/env python3
"""Count full-domain errors, including circuits rejected by early-abort audit."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import hashlib, json
import numpy as np
from refit_intercept import read_total
root=Path("results")
def audit(path):
    total=read_total(Path("orig/narrow/audit34.py"),path)
    truth=np.memmap("work/exact_target.bin",dtype="<u8",mode="r",shape=(len(total),2))
    d=(total-truth[:,0]).view(np.int64)
    error=np.abs(d); t=truth[:,1].astype(np.int64)
    margin=t-error; ratio=error/t
    adjusted=[]
    for i in np.flatnonzero(margin<0):
        if len(adjusted)==16:break
        adjusted.append(int(i)+1)
    return dict(name=path.parent.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
       inputs=len(total),violations=int((margin<0).sum()),nonpositive_margins=int((margin<=0).sum()),
       first_bad=adjusted,min_margin_ticks=int(margin.min()),
       worst_ratio=float(ratio.max()),worst_x=int(np.argmax(ratio))+1)
if __name__=="__main__":
    paths=[]
    for d in sorted(root.iterdir()):
        k=d/"invsqrt.kmb"
        if k.exists():paths.append(k)
    receipt=Path("work/census.json")
    out=json.loads(receipt.read_text()) if receipt.is_file() else []
    present={r["sha256"] for r in out}
    paths=[f for f in paths if hashlib.sha256(f.read_bytes()).hexdigest() not in present]
    with ProcessPoolExecutor(max_workers=4) as p:
        for r in p.map(audit,paths):
            out.append(r)
            Path("work/census.json").write_text(json.dumps(out,indent=2)+"\n")
