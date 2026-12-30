from masks import *
from scipy.optimize import linear_sum_assignment as assign
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
def neighbors(rows):
 n=rows.shape[0]
 offset=np.arange(75*7*n)
 idx=offset//525
 edge=(offset//7)%75
 bit=offset%7
 x=rows[idx]
 x[offset,edge]^=1<<bit
 v=reconstruct_u_vectors(x/64,E)
 return v/np.linalg.norm(v,axis=1,keepdims=True),idx,edge,bit
def error(t,T,M,H):
 p=assign(-abs(H@T))[1]
 Y=H.T*t[p]@H-M
 return np.linalg.norm(Y),p
def scan():
 data=np.load('cart.npz')
 M=data['M'];v=data['v']
 t,T=np.linalg.eigh(M)
 H=v[:76].copy()
 e1,p0=error(t,T,M,H)
 print('base',e1)
 Z=masks(W,E)[0]
 winners=[]
 for k in range(76):
    u,_,e,b=neighbors(W[k:k+1])
    old=H[k].copy()
    assigned=abs(H@T)
    overlaps=abs(u@T)
    for j,g in enumerate(u):
        if Z[k,e[j]] or (e[j]==0 and b[j]==6):continue
        assigned[k]=overlaps[j]
        p=assign(-assigned)[1]
        H[k]=g
        f=np.linalg.norm(H.T*t[p]@H-M)
        if f<.02:
            winners.append([k,int(e[j]),int(b[j]),float(f),int(np.count_nonzero(p!=p0))])
    H[k]=old
 print('improved',len(winners),'same matching',sum(w[4]==0 for w in winners),flush=True)
 winners.sort(key=lambda w:w[3]); print(winners[:14])
 Path('one.json').write_text(json.dumps(winners))
if __name__=='__main__':scan()
