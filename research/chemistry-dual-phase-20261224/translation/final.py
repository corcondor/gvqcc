from tail import *
a,b,c0,h,nt,nc=map(int,(S/f'{k}.ans').read_text().split())
F=G[:90]+[uv[i][0]for i in [a,b,c0,h]]
err=score(F)
print('residue',hex(err))
assert not err
def cert(F):
 B=bs([tensor(v,t)for a,b,t in F for v in(a,b)])
 sol=[red(B,w)[1] for w in diffs]
 H=[sum((y>>j&1)<<i for i,y in enumerate(sol))for j in range(188)]
 L=data[0]^XX(tensor(a&b,t)for a,b,t in F)
 C=[v[0]^XX(t for j,(_,_,t)in enumerate(F) if ((sol[i]>>(2*j))&3)==3) for i,v in enumerate(rows)]
 ch=[sum(((v>>j)&1)<<i for i,v in enumerate(C))for j in range(30)]
 assert all(not ((x&d).bit_count()&1)for x in H+ch)
 for i,v in enumerate(rows):
  for l in range(8):
   y=C[i]^(((L>>(30*(l-1)))&((1<<30)-1))if l else 0)
   for j,(a,b,t) in enumerate(F):
    la=(a>>(l-1)&1) if l else 0
    lb=(b>>(l-1)&1) if l else 0
    if (la^(H[2*j+1]>>i&1)) and (lb^(H[2*j]>>i&1)):y^=t
   assert y==v[l]
 return dict(bank=k,relation=hex(d),translation=rho,gates=F,constant_high=list(map(hex,ch)),high_vu=list(map(hex,H)),constant_low=hex(L),dual=D['dual_line'],groups=nt,tuples=nc)
(S/f'fold{k}.json').write_text(json.dumps(cert(F)))
