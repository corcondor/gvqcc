"""Longer runs on joint refits, checked in the physical 2926-dimensional space."""
from refit import *

def check(order,w):
    z=np.load("matrix.npz")
    d=(z['Q']@z['R']).transpose(1,0,2).reshape(2926,N)
    M=d[:,order].reshape(len(d),g,n).transpose(1,0,2)@w
    M=M.transpose(1,0,2).reshape(len(d),-1)
    return np.linalg.norm(z['F']-M@M.T)

def run(name):
    best=min(json.loads(Path(name+'.json').read_text()),key=lambda x:x['finish'])
    rows=best['rows'] if 'rows' in best else [best['i'],best['j']]
    order=ids.copy()
    order[rows]=np.roll(rows,-1)
    r,w=refit(prepare(),order,int(sys.argv[2]))
    truth=check(order,w)
    assert abs(r['finish']-truth)<1.e-8
    r.update(rows=rows,direct=truth)
    Path('polish_'+name+'.json').write_text(json.dumps(r,indent=2)+'\n')
    np.savez('polish_'+name+'.npz',p=order,w=w)
    print(name,r,flush=True)

if __name__=='__main__':run(sys.argv[1])
