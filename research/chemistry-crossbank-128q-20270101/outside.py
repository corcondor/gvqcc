from proof import *
def expand(k):
 st=T[k];S=basis(s for a,b,s in st[2])
 rng=random.Random(k+9001);best=None;last=[]
 d=int(next(z['dimC'] for z in original if z['bank']==k))
 for size in (18,15,12,9,6,3):
  for t in range(3):
   pairs=[(rng.randint(1,4095),comb(S,rng.randrange(1,1<<len(S))))for _ in range(size)]
   try:res=proof(k,st,[tensor(l,s)for l,s in pairs])
   except AssertionError:continue
   if res['dimC']==d+size:
    res['extensions']=pairs
    print(k,size,res['directions'],len(res['possible_omissions']),flush=True)
    return res
 raise RuntimeError(k)
if __name__=='__main__':
 w,T=data('cbopt')
 original=json.loads(Path('cross/proof.json').read_text())
 with multiprocessing.get_context('fork').Pool(5) as pool:result=pool.map(expand,[z['bank'] for z in original])
 Path('cross/outside.json').write_text(json.dumps(result,indent=1))
