"""Lineage: Syed Asad Ali (original InvSqrt). Combine the isolated rewrites."""
from build import *
def merge():
 def read(f):return str(kickmix.Circuit.from_file(f)).splitlines()[23:]
 p=read('combined36.kmb')
 tree=read('tree36.kmb')
 assert p[:8225]==tree[:8225] and p[8239:15750]==tree[8236:15747]
 a=State();a.apply(p[:6609]);b=a.fork()
 old=p[6609:8239]
 m=make(json.loads(Path('selector.json').read_text())['columns'])+tree[7257:8236]
 a.apply(old,True);b.apply(m,True)
 for x in ('q','rot','sign','stack','hmr'):
  assert getattr(a,x)==getattr(b,x),x
 diff=sorted(k for k in a.bits.keys()|b.bits.keys() if a.bits.get(k,{})!=b.bits.get(k,{}))
 assert not any(k in z.split() for k in diff for z in p[8239:])
 print('proof PASS, dead classical differences:',diff)
 new=raw[:23]+p[:6609]+m+p[8239:]
 path='joint36.kmb'
 kickmix.Circuit('\n'.join(new)+'\n').to_file(path,format='kmb')
 assert str(kickmix.Circuit.from_file(path)).splitlines()==new
 for f in ['combined36.kmb',path]:print(count(f))
if __name__=='__main__':merge()
