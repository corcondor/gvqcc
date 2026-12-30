from one import *
def scan():
 data=np.load('cart.npz')
 M=data['M'];v=data['v']; A=data['A'].reshape(-1,76,76);L=data['L'].reshape(-1,76,76)
 b=data['b']; l=data['l']; c=data['c']; e2=data['e2']
 Z=masks(W,E)[0]
 old=v[76:]
 def diag(V,A):return np.sum((V@A)*V,axis=-1)
 aold=diag(old[:,None],A)
 lold=diag(old[:,None],L)
 pred=[]
 for start in range(0,len(old),30):
    s=slice(start,start+30)
    u,_,e,k=neighbors(W[76:][s])
    u=u.reshape(-1,525,76)
    d=2*(1-np.sum(old[s,None]*u,axis=2)**2)
    g=diag(u,A[s])-aold[s]; h=diag(u,L[s])-lold[s]
    B=b[s,None]
    first=4*g+2*d*l[s,None]+2*h**2+4*B*d*h+(B*d)**2
    low=first-2*B*d*e2
    skip=Z[76:][s][:,e[:525]]|((e[:525]==0)&(k[:525]==6))[None]
    hit=(low<(.02**2-e2**2)+1e-16)&(~skip)
    rows,targets=np.where(hit)
    for i,j in zip(rows,targets):
        pred.append([start+i,int(e[j]),int(k[j]),float(first[i,j]),float(low[i,j]),u[i,j]])
 print('survivors',len(pred),flush=True)
 S=np.load('S.npy',mmap_mode='r')
 winners=[]; e1pass=[]
 for block in range(0,len(pred),256):
    entries=pred[block:block+256]
    I=np.array([p[0]for p in entries])
    U=np.array([p[-1]for p in entries]); q=old[I]
    D=(U[:,:,None]*U[:,None,:]-q[:,:,None]*q[:,None,:]).reshape(len(U),-1)
    exact=np.array([p[3]for p in entries])+2*b[I]*np.sum((D@S)*D,axis=1)
    for j in np.where(exact<=.02**2-e2**2)[0]:
        r=int(I[j]);seq=entries[j]
        m=M-c[r]*D[j].reshape(76,76)
        eps,T=np.linalg.eigh(m)
        e1=error(eps,T,m,v[:76])[0]
        win=[76+r,seq[1],seq[2],float(np.sqrt(e2**2+exact[j])),float(e1),float(np.sum(abs(eps))-np.sum(eps))]
        winners.append(win)
        if e1<.02:e1pass.append(win)
 print('e2pass',len(winners),'e1pass',len(e1pass),flush=True)
 print('top',sorted(winners,key=lambda v:v[4])[:12])
 Path('two.json').write_text(json.dumps(winners))
if __name__=='__main__':scan()
