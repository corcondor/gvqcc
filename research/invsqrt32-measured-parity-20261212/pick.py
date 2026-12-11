from grow import *
from rank import score,rank
from triples import emit
import csv
words=words32() & np.uint64((1<<36)-1-(1<<20))
def select(q):
    pred=A[:,27].copy()
    for block in q['blocks']:
        flag=np.ones(len(t),np.uint8)
        for v,inv in block:
            flag &= (np.bitwise_count(words & v)&1)^inv
        pred ^= flag
    m,h,I,e=lp(pred)
    q.update(weights=h.tolist(),margin=m,flips=int((pred!=A[:,27]).sum()))
    return q
def job(f):
    q=json.load(open('runs/'+f))
    q=select(q)
    Path('runs/eval_'+f).write_text(json.dumps(q))
    print(f,q['margin'],q['flips'],score(q),flush=True)
if __name__=='__main__':
    with Pool(4) as pool:pool.map(job,[f for _,f,_ in rank()[:8]])
    winner=rank('eval')[0][1]
    q=json.load(open('runs/'+winner))
    Path('runs/plan.json').write_text(json.dumps(q,indent=2))
    print(winner,emit('parent.kmb',q,'runs/best.kmb'))
