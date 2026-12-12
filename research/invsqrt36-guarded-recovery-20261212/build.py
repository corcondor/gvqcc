"""Original InvSqrt builder Syed Asad Ali. See NOTICE. 36Q carry synthesis."""
from pathlib import Path
import kickmix,hashlib, re
src=Path('combined36.kmb')
assert hashlib.sha256(src.read_bytes()).hexdigest()=='8c437657f3ddb48704bf250b04b6117c04e3d7820bfb387de9c9177b83dfa5df'
raw=str(kickmix.Circuit.from_file(str(src))).splitlines()
r=raw[23:]
def window(z):
 lo=9602+325*(z-1) if z else 9290
 hi=lo+298 if z else 9577
 return lo,hi
def emit(z):
 lo,hi=window(z)
 gates=[list(map(int,re.findall(r'q(\d+)',s))) for s in r[lo:lo+75] if s.startswith('CCX')]
 a=[w[0] for w in gates[:-1]]
 assert a==[35,16,34,21,18,1,27]
 d=[w[1] for w in gates]+[gates[-1][2]]
 p=int(r[lo+1].split()[1][1:])
 c=[14,15,14,30,14,15,14]
 b=2200+12*z
 out=[]
 def g(name,*w,bit=None):
  S=name+''.join(' q%d'%x for x in w)
  if bit is not None:S+=' if b%d'%bit
  out.append(S)
 def h(q,j):out.append(f'HMR q{q} b{j}')
 def push(j):g('PUSH_CONDITION',bit=j)
 def pop():g('POP_CONDITION')
 def origin():
  g('CX',p,c[0])
  if z:g('X',c[0])
 def first():
  g('CCX',a[0],d[0],c[0]);origin()
 def clear0(j):
  origin();h(c[0],j);g('CZ',a[0],d[0],bit=j)
 def calc(i):
  k=c[i-1];g('CX',k,a[i]);g('CCX',a[i],d[i],c[i]);g('CX',k,a[i]);g('CX',k,c[i])
 def free(i,m):
  k=c[i-1]
  g('CX',k,c[i]);h(c[i],m)
  g('CZ',a[i],d[i],bit=m);g('CZ',k,d[i],bit=m)
 def skip(i):
  k=c[i-2]
  g('CZ',a[i],d[i]);g('X',d[i]);g('CZ',d[i],k);g('CX',k,a[i-1])
  g('CCZ',a[i-1],d[i-1],d[i]);g('CX',k,a[i-1]);g('X',d[i])
 for i in range(7):
  if i==0:first()
  else:
   g('CX',c[i-1],d[i]);calc(i)
  g('Z',c[i],bit=438-7*z+i)
  if i==1:clear0(b)
  if i==3:free(2,b+2);h(c[1],b+1)
  if i==5:free(4,b+4)
 g('CX',c[6],d[7]);g('X',c[6]);g('CCX',c[6],d[7],d[8]);g('X',c[6]);g('CX',c[6],d[8])
 free(6,b+6)
 h(c[5],b+5);push(b+5);skip(5);pop()
 h(c[3],b+3)
 u=b+7
 for j in (b+1,b+3):out.append(f'BIT_INVERT b{u} if b{j}')
 push(b+1);out.append(f'BIT_INVERT b{u} if b{b+3}');pop()
 push(u);first()
 g('Z',c[0],bit=b+1);g('CZ',a[1],d[1],bit=b+1);g('CZ',c[0],d[1],bit=b+1)
 push(b+3);calc(1);skip(3);free(1,b+8);pop()
 clear0(b+9);pop()
 for i in range(1,7):g('CX',a[i],d[i])
 return out
def assemble():
 import cut7
 lines=cut7.patch(r)
 for z in reversed(range(14)):
  lo,hi=window(z)
  lines[lo:hi]=emit(z)
 return lines
def save(lines,f):
 kickmix.Circuit('\n'.join(raw[:23]+lines)+'\n').to_file(f,format='kmb')
if __name__=='__main__':save(assemble(),'branch36.kmb')
def final():
 sr=Path('rank36.kmb')
 assert hashlib.sha256(sr.read_bytes()).hexdigest()=='777e33487aec0e91d9a4c5e4bc1aeddebe2a255f9c38ffbc0118fab89ae9ddd3'
 R=str(kickmix.Circuit.from_file(str(sr))).splitlines()
 assert R[:23]==raw[:23];R=R[23:]
 assert R[9290-55:15591-55]==r[9290:15591]
 u=assemble()
 return R[:9290-55]+u[9290:-len(r[15591:])]+R[15591-55:]
if __name__=='__main__':save(final(),'joint14.kmb')
