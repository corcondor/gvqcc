"""Compose the two individually checked rewrites. Original builder Syed Asad Ali."""
from choice import *
from inv_guard import audit,NativeKMB
import tempfile
def guards(path,lo,hi):
 k=NativeKMB.read(path)
 b,g,*_=audit(k)
 seen={}
 for i in range(lo,hi):
  u=k.ops[i]
  if u.raw&127!=80:continue
  j=u.measurement
  if j in seen:
   assert b.AND(seen[j],g[i])==0
   print('disjoint HMR branches for b'+str(j))
  seen[j]=b.OR(seen.get(j,0),g[i])
def run():
 assert count('rank36.kmb')['sha256']=='777e33487aec0e91d9a4c5e4bc1aeddebe2a255f9c38ffbc0118fab89ae9ddd3'
 late=str(kickmix.Circuit.from_file('late/plus.kmb')).splitlines()[23:]
 assert late[:19502]==ops0[:19502] and late[20019:]==ops0[19955:]
 block=replacement()
 prove(block)
 with tempfile.TemporaryDirectory() as d:
  p=d+'/path36.kmb'
  write(ops0[:L]+block+late[R:],p)
  guards(p,L,L+len(block))
  assert Path(p).read_bytes()==Path('path36.kmb').read_bytes()
 print('binary match')
if __name__=='__main__':run()
