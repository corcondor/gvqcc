"""Best directed additive surrogates for every simple group-cycle length."""
import ctypes as ct
from refit import *
import math
def solve():
    so=ct.CDLL('./tour.so')
    arr=np.ctypeslib.ndpointer(np.float64,flags="C_CONTIGUOUS")
    so.tour.argtypes=[arr,arr,np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS')]
    so.tour.restype=None
    z=np.load('scan.npz')
    d=np.ascontiguousarray(z['one'])
    scores=np.empty(10)
    path=np.full((10,10),-1,np.int32)
    so.tour(d,scores,path)
    assert abs(scores[2]-(d+d.T).min())<1e-13
    src=prepare()
    trials=[]
    for k in range(2,10):
        rows=path[k,:k].astype(int)
        assert len(set(rows//127))==k and min(rows//127)==rows[0]//127
        assert abs(scores[k]-d[rows,np.roll(rows,-1)].sum())<1e-13
        order=ids.copy()
        order[rows]=np.roll(rows,-1)
        result,w=refit(src,order,95)
        result.update(length=k,rows=rows.tolist(),additive=scores[k],joint_interactions=result['start']**2-z['base']**2-scores[k],
                      count=math.comb(9,k)*math.factorial(k-1)*127**k)
        print(result,flush=True)
        trials.append(result)
        Path('tour.json').write_text(json.dumps(trials,indent=2)+'\n')
if __name__=='__main__':solve()
