from walk import *
def restore(Y):
 n=sum(1<<(i)for i in range(95))
 assert Y[0]==n
 ix={sum((v>>j&1)<<a for a,v in enumerate(X0[:8])):j for j in range(383)}
 lookup={k:m for m,k in enumerate(ix)}
 seq=[lookup[sum((v>>j&1)<<a for a,v in enumerate(X0[:8]))]for j in range(383)]
 Z=[sum(((v>>k)&1)<<j for j,k in enumerate(seq))for v in Y]
 assert Z[:8]==X0[:8] and Z[13:]==[D[4],D[5],D[6],D[3]]
 return Z
def rev(m,Z):
 return ev(m>>12,Z)&ev(m&4095,Z)
original={};seen={}
for i in range(4):
 X,O,CA=pickle.load(open('opt%d.p'%i,'rb'))
 print(i,O)
 seen[cn(X)]='orig%d'%i
print('original spaces',len(seen))
for k in range(3):
 y=list(map(int,open(f'tri{k}').read().split()));Y=[a+(b<<64) for a,b in zip(y[::2],y[1::2])]
 for w in 'fh':
  for j in range(2):
   for l in open(f'{w}{k}{j}'):
    first,p,*order=map(int,l.split())
    Z=Y[:11]
    Z.append(rev(first,Z)if w=='h' else (Z[6]^ev(first,Z)) & (Z[7]^ev(first,Z)))
    Z.append(rev(p,Z));Z.extend(Y[11:])
    assert len(bs(Z))==17
    U=restore(Z)
    tag=cn(U)
    print(w,k,j,l.strip(),seen.get(tag,'NEW'),flush=True)
    if tag in seen: continue
    name=f'{w}{k}{j}_{first}_{p}'
    seen[tag]=name;original[tag]=U
    O=(65536,32768,16384,8192,128,64)
    test(U,O,name)
print('total',len(seen))
