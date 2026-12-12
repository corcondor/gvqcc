"""Recompute the 13-switch exclusion for early36. Run beside prefix_selector.py and prefix_13.py."""
import sys,json,subprocess as sp,concurrent.futures,tempfile
from pathlib import Path
here=Path(__file__).resolve().parent
def collect(logs):
    states=[[list(map(int,x.split())) for x in log.splitlines()] for log in logs]
    for s in states:
        assert len(s)==14 and all(row[0]==i for i,row in enumerate(s))
        assert all(s[k][3]==s[k+1][1] for k in range(13))
        assert s[13][2]==0
    a=[[sum(s[k][t] for s in states) for t in range(4)] for k in range(14)]
    for k,r in enumerate(a):r[0]=k
    a[0][1:3]=[1,1]
    assert a[1][1]==2836 and a[7][1:]==[29312,0,0]
    return dict(model='12 data wires, arbitrary common reversible linear maps, arbitrary functions of the selector controlling transvections',
       interval=[633,719],tested_levels=[0,1,2,3,4],shards=len(states),counts_by_shard=states,
       columns=['number_peeled','tested','surviving','next_proposals'],counts=a,
       rejected_count=13,parent_paid=14,minimum_in_model=14)
def run(parent,mask_file):
    raw=sp.check_output([sys.executable,str(here/'peel_input.py'),str(parent),str(mask_file)])
    with tempfile.TemporaryDirectory() as tmp:
        binary=str(Path(tmp)/'peel')
        sp.run(['g++','-O3','-std=c++20','-march=native',str(here/'prefix_peel.cpp'),'-o',binary],check=True)
        def task(i):
            r=sp.run([binary,'13','4',str(i)],input=raw,capture_output=True,check=True)
            assert not r.stdout,r.stdout
            return r.stderr.decode()
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            result=collect(list(pool.map(task,range(4))))
    return result
if __name__=='__main__':print(json.dumps(run(sys.argv[1],sys.argv[2]),indent=2))
