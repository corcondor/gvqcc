"""Arithmetic replay of all distinct default quadratic tables and omissions."""
from sweep import *
from math import isqrt
import numpy as np
def reference():
    x=np.empty((3_133_452,2),dtype='<u8')
    for j in range(1,len(x)+1):
        r=isqrt((1<<130)//j)
        x[j-1]=((r+1)//2%(1<<64),r>>25)
    return x.tobytes()
def replay(dataset):
    rows=list(csv.DictReader(open('results/'+dataset+'.csv')))
    unique={}
    for r in rows:
        assert r['edge']=='233' and r['drop']=='3'
        unique.setdefault((r['table_sha'],key((r['rad'],r['sk']))),r)
    data=[]
    for r in unique.values():
        tbl=ROOT/(r['table_sha']+'.tbl')
        data.append(r['rad']+' '+r['sk']+'\n')
        data.extend(' '.join(map(str,x))+'\n' for x in json.loads(tbl.read_text()))
    raw=subprocess.run(['./exact'],input=reference()+''.join(data).encode(),capture_output=True,check=True)
    results=raw.stdout.decode().splitlines()
    assert len(results)==len(unique)
    fields='violations first_violation worst_ratio worst_x min_margin_units min_margin_x'.split()
    lookup=dict(zip(unique,results))
    with open('results/'+dataset+'_exact.csv','w') as f:
        wr=csv.DictWriter(f,[*rows[0],*fields])
        wr.writeheader()
        for r in rows:
            result=lookup[(r['table_sha'],key((r['rad'],r['sk'])))]
            wr.writerow({**r,**dict(zip(fields,result.split()))})
if __name__=='__main__':
    replay(sys.argv[1])
