"""Rebuild all 9 sets of coefficients for the best projected 3-cycles."""
from refit import *
z=np.load('matrix.npz')
Q=z['Q'];D=(Q@z['R']).transpose(1,0,2).reshape(2926,N)
F=z['F']
def actual(order,w):
    M=D[:,order].reshape(len(F),g,n).transpose(1,0,2)@w
    M=M.transpose(1,0,2).reshape(len(F),-1)
    return np.linalg.norm(F-M@M.T)
src=prepare()
trials=[]
cycles=json.loads(Path('cycles.json').read_text())
assert len(cycles)==168
for c in sorted(cycles,key=lambda w:w['projected_min'])[:int(sys.argv[1])]:
    rows=c['best_rows']
    order=ids.copy()
    order[rows]=np.roll(rows,-1)
    r,w=refit(src,order,95)
    assert abs(r['start']-c['projected_min'])<1e-8
    truth=actual(order,w)
    assert abs(r['finish']-truth)<1.e-8
    r.update(rows=rows,direct=truth)
    print('refit',r,flush=True)
    trials.append(r)
    Path('refitcycles.json').write_text(json.dumps(trials,indent=2)+'\n')
