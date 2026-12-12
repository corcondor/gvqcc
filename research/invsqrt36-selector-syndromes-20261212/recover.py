"""Compile every surviving three-product control space and compare distinct suffixes."""
from batch import *
def scan():
 Z=read('spaces')
 jobs=[]
 for i in sorted({r['index']for r in Z}):
  rows=[r for r in Z if r['index']==i]
  assert len(rows)==2
  N=rows[0]['masks'][:3];b=bsol(N);assert b
  A=[h for h in span(N) if len(prefixes(h))==2]
  options=[O for n in range(3,-1,-1)for O in combinations(A,n)if len(set(sum([prefixes(x)for x in O],[])))==2*n]
  for H in options:
   print('compile',i,H,flush=True)
   try:p=gen(H,b,(N,rows))
   except ValueError:print('unable to extend');continue
   if not p:print('phase fails');continue
   q=raw[:23]+s[:19386]+p+s[19938:]
   name='routed'+str(i)+'_'+'_'.join(map(str,H))+'.kmb'
   kickmix.Circuit('\n'.join(q)+'\n').to_file(name,format='kmb')
   assert tape_local(name)==q
   jobs.append(name)
 print('count',len(jobs),flush=True)
 sym.N=3133452;sym.ALL=(1<<sym.N)-1;sym.ONE=sym.scalar(sym.ALL)
 import certify
 certify.check(jobs)
if __name__=='__main__':scan()
