"""36Q inverse square root derived from Syed Asad Ali's circuit. See NOTICE.
Synthesize a cared decoder, measurement correction and 13 carry trees."""
from carry import Op,NativeKMB,main
from expected import count
from fast import vec,Path,xorlist
import itertools,json
import kickmix as km
W=[36]+list(range(15,22))+[30]
def parity(a,t):
 return [('X q%d'%t if k==36 else f'CX q{k} q{t}')for k in a if k!=t]
def lin(a,m):
 return [('NEG' if k==36 else f'Z q{k}')+f' if b{m}' for k in a]
def wires(v):return [W[k]for k in vec(v)]
def pair(a,b,t,m=None):
 p=next(i for i in a if i!=36)
 x=parity(a,p)
 bb=set(b)
 if p in bb:bb^=set(a);bb.add(p)
 q=next(i for i in sorted(bb)if i not in [p,36])
 x+=parity(sorted(bb),q)
 g=f'CCX q{p} q{q} q{t}' if m is None else f'CZ q{p} q{q} if b{m}'
 return x+[g]+x[::-1]
def split(t):
 pairs=list(itertools.combinations(range(1,9),2));a=t&511
 v=[0]*9;L=[]
 for k in vec(t>>9):
  i,j=pairs[k];v[i]^=1<<j;v[j]^=1<<i
 while any(v):
  i=next(i for i,x in enumerate(v)if x);j=vec(v[i])[0]
  x,y=v[i],v[j]
  L.append((wires(x),wires(y)));a^=x&y
  for k in vec(x):v[k]^=y
  for k in vec(y):v[k]^=x
 return L,wires(a)
def decode(f,qs,b,erasebit):
 out=[];parent={0:36}
 def enter(i):
  nonlocal b
  if i:
   l,a,d,c=f[i-1];t=22 if not l else 27;parent[i]=t
   aa=wires(a^(1 if l==0 else 0))+([parent[l]] if l else []);dd=wires(d);cc=wires(c)
   out.extend(pair(aa,dd,t)+parity(cc,t))
  u=qs[i];tar=34 if i else 35
  if i and u==1:out.append(f'CX q{t} q35')
  if u>1 or not i:
   L,C=split(u)
   for x,y in L:out.extend(pair(x,y,tar))
   out.extend(parity(C,tar))
   if i:
    out.extend([f'CCX q{t} q34 q35',f'HMR q34 b{b}']+lin(C,b))
    for x,y in L:out.extend(pair(x,y,tar,b))
    b+=1
  for j,(l,*_)in enumerate(f,1):
   if l==i:enter(j)
  if i:
   out.extend([f'HMR q{t} b{b}']+pair(aa,dd,t,b)+lin(cc,b));b+=1
 enter(0);out.append(f'Z q35 if b{erasebit}')
 dec=km.Circuit('\n'.join(out)+'\n');dec.to_file('local.tmp',format='kmb')
 r=NativeKMB.read('local.tmp').ops;Path('local.tmp').unlink()
 return r,b
def portable(ops):
 out=[]
 for o in ops:
  c=o.raw&127
  if c==64:continue # fresh, initially 0
  if c==65:out.append(Op(66,(),o.measurement));continue # mutually exclusive incoming arcs
  if o.condition is not None and o.condition>>31:
   j=o.condition&0x7fffffff;inv=Op(66,(),j);assert c==1
   # undo just after pop, enclosing only a single conditional
   out.extend([inv,Op(129,(),None,j)])
  else:out.append(o)
  if c==1 and o.condition is None:
   if stack.pop():out.append(stack_inv.pop())
  elif c==1:
   if o.condition>>31:stack.append(True);stack_inv.append(inv)
   else:stack.append(False)
 assert not stack
 return out
stack=[];stack_inv=[]
def noswap(src,dst):
 k=NativeKMB.read(src);out=[]
 for o in k.ops:
  if o.raw&127!=50:out.append(o);continue
  a,b,c=o.wires;v=Op(33,(b,c));out.extend([v,Op(49+(o.raw&128),(a,c,b),None,o.condition),v])
 k.ops=out;Path(dst).write_bytes(k.to_bytes());print(dst,count(dst),flush=True)
def integrate():
 k,p,b=main('start.kmb',None);e=k.header[2]
 f,Q=json.loads(Path('solution.json').read_text())
 dec,b=decode(f,Q,b,e);out=[];pos=0
 for i,(l,h,r)in enumerate(p):
  out+=k.ops[pos:l]
  if not i:out.append(Op(80,(35,),e))
  out+=portable(r);pos=h
 out+=dec+k.ops[pos:]
 k.ops=out;head=list(k.header);head[2]=b;k.header=tuple(head)
 Path('forest.kmb').write_bytes(k.to_bytes())
 print('decoder paid',sum((o.raw&127)==49 for o in dec),'forest',count('forest.kmb'))
if __name__=='__main__':
 noswap("small.kmb","small_noswap.kmb")
 integrate()
