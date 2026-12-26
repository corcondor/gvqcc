from inner import *
import json
from rebuild import preparekill
def lift(D,v):
 return sum(1<<a for i in ids(v) for a in D['rows'][i].values())
def setup(D):
 fixed=[lift(D,w)for w in D['fix14_199']]+addresses[4:7]
 p1,p2,p3=[lift(D,D[s+'_199'])for s in ['p1','p2','p3']]
 x,y,z=addresses[4],addresses[5]^p2,addresses[6]^p3
 V=[p2,p3,x&y,x&z,y&z,x&y&z]
 L=[sum(1<<a for r in D['rows']for j,a in r.items() if j!='0' and i>>(int(j)-1)&1)for i in range(128)]
 ctrl=[(lift(D,u)^L[p],lift(D,v)^L[q])for u,v,(p,q,t)in zip(D['hu_199'],D['hv_199'],D['gates'])]
 return fixed+[p1],V,ctrl
def test(T):
 try:preparekill(T,17);return 'ok'
 except AssertionError as e:return str(e).split('at ')[1]
if __name__=='__main__':
 D=json.load(open(sys.argv[1]));fixed,V,ctrl=setup(D)
 for n in (36,37,38):
    tt=fixed+[v for g in D['ord_full'][-n:]for v in ctrl[g]]
    for mask in [1,6,7,22,23,2,9,11,25,27]:
        print(n,mask,test(tt+[apply(V,mask)]),test(tt+[apply(V,mask),V[0]]),test(tt+[apply(V,mask),V[1]]))
