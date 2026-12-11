"""Enumerate radices exactly, reuse only arithmetically identical fits."""
import csv, hashlib, itertools, json, math, os, subprocess, sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

ROOT = Path('cache')
ROOT.mkdir(exist_ok=True)
PARENT='2222223333333'
PERIOD='2333'*3
GROUP='222'+'3'*9
SEED='33333333333'
def digits(rad):
    w=1
    for r in rad:
        yield int(r),w
        w*=int(r)

def skips(rad):
    return ''.join(chr(65+max(0,12-w.bit_length())) for r,w in digits(rad))

def layouts(b,t):
    for ii in itertools.combinations(range(b+t),b):
        yield ''.join('2' if i in ii else '3' for i in range(b+t))

def key(case):
    rad,sk,*rest=case
    return tuple((r,w,z) for (r,w),z in zip(digits(rad),sk) if z!='A'),tuple(rest)

def run(case):
    rad,sk,edge,drop,mode=case
    fit=subprocess.run(['./fit',rad,sk,edge,str(drop),str(mode)],capture_output=True,check=True)
    bad,ratio,margin=fit.stderr.decode().split()
    sha=hashlib.sha256(fit.stdout).hexdigest()
    (ROOT/(sha+'.tbl')).write_bytes(fit.stdout)
    return dict(bad_charts=int(bad),bound=float(ratio),margin_floor_ps=float(margin),table_sha=sha)

def search(name,cases):
    cases=list(dict.fromkeys(cases))
    uniq={key(c):c for c in cases}
    print(name,len(cases),len(uniq),flush=True)
    with ThreadPoolExecutor(max_workers=int(os.getenv('JOBS','5'))) as ex:
        fits=dict(zip(uniq,ex.map(run,uniq.values())))
    rows=[]
    for case in cases:
        rad,sk,edge,drop,mode=case
        n=rad.count('3')
        rot=22*len(rad)+n-sum(ord(i)-65 for i in sk)
        row=dict(rad=rad,sk=sk,edge=edge,drop=drop,mode=mode,eff_base=round(math.exp(sum(math.log(int(r)) for r in rad)/len(rad)),8),linear_rot=rot,**fits[key(case)])
        rows.append(row)
    with open('results/'+name+'.csv','w') as out:
        wr=csv.DictWriter(out,rows[0].keys())
        wr.writeheader()
        wr.writerows(rows)
    return rows

def first():
    return search('orders',[(rad,skips(rad),'233',3,0) for rad in [*layouts(3,9),SEED,PARENT,'2'*9+'3'*6]])
if __name__=='__main__':
    first()
