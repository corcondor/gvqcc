"""From an unmodified verified 3160 directory (dfthcsos/) rebuild the extended-selector circuits."""
import os,sys,shutil
from pathlib import Path
if not Path('parent').exists():shutil.copytree('dfthcsos','parent')
from agrow import build
from markers import apply_markers
from emit import *
def retry(source,out):
 cert=json.loads(Path(source).read_text())
 k=cert['k']
 q,t=json.loads(Path(cert['source']).read_text())
 pg,s,f,V,z,m,_=build(k,q,replay=t)
 assert m==cert['anchor_mask']
 pg=apply_markers(pg,s,V,cert['markers'])
 assert produce(pg,out)==cert['paid']==len(simulate(k)[1])-1
if __name__=='__main__':
 out=Path(sys.argv[1])/'dfthcsos'
 shutil.copytree('dfthcsos',out)
 for a in sys.argv[2:]:retry(a,out)
 check(out)
