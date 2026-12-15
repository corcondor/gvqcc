from prepare import *
import sys,random,subprocess
os.environ['PARENT']='parent'
sys.path.insert(0,'head')
from build import ints_annih,intersect
from gf2 import Ech,CombEch
from anchors import find_anchors
def readf(fname):
 d=list(map(int,Path(fname).read_text().split()))
 return [(x+(y<<64),u+(v<<64))for x,y,u,v in zip(d[1::4],d[2::4],d[3::4],d[4::4])]
def profile(C,ms,early,o,anchors=(),verbose=False):
 H=rank(C+ms);X=C[:];peak=0;over=[];last=0
 for i,j in enumerate(o):
  old=rank(X);X+=ms[2*j:2*j+2]
  c=rank(X);t=rank(C[:9]+list(anchors)+[ms[2*l+b]for l in o[i:]for b in [0,1]])
  if c==old:continue
  w=c+t-H
  if verbose:print(i,j,c,t,w)
  if w>87:over.append((i,w-87))
  peak=max(peak,w);last=i
 return peak,over,last
