"""Cancel commuting linear gates, and factor complete bipartite phase terms."""
from pathlib import Path
from itertools import groupby
import kickmix as km
import sys,shutil
from probe import inds
def reduce_linear(block):
 # A gate can cancel an earlier copy if neither has a read/write
 # conflict with intervening gates. Keep per-wire access epochs.
 read=[-1]*128;write=read.copy();last={};out=[]
 for line in block:
  op,*s=line.split();args=[int(x[1:]) for x in s];t=args[-1]
  i=last.get(line,-1)
  if i>=0 and read[t]<i and all(write[x]<i for x in args[:-1]):
   out[i]=None;last.pop(line)
  else:
   i=len(out);last[line]=i;write[t]=i
   for x in args[:-1]:read[x]=i
   out.append(line)
 return [x for x in out if x]
def phases(lines):
 if len(lines)<7:return lines
 g=[0]*128;rest=[]
 bit=lines[0].split()[-1]
 for line in lines:
  q=line.split()
  assert q[-2:]==['if',bit]
  if q[0]!='CZ':rest.append(line);continue
  a,b=[int(x[1:]) for x in q[1:3]]
  g[a]^=1<<b;g[b]^=1<<a
 # Group neighbors in pairs. CX i->j, phase on j, then undo.
 order=sorted(range(128),key=lambda i:-g[i].bit_count())
 for i in order:
  while g[i].bit_count()>2:
   n,j=max(((g[i]&g[j]).bit_count(),j) for j in order if i!=j)
   if n<=2:break
   rest.append(f'CX q{i} q{j}')
   for u in inds(g[i]&g[j]):
    rest.append(f'CZ q{j} q{u} if {bit}')
    g[i]^=1<<u;g[j]^=1<<u;g[u]^=(1<<i)|(1<<j)
   rest.append(f'CX q{i} q{j}')
 for a in range(128):
  rest.extend(f'CZ q{a} q{b} if {bit}' for b in inds(g[a]) if a<b)
 return rest
def kind(x):
 op=x.split()[0]
 if op in ('X','CX','CCX'):return 'linear'
 if op in ('CZ','Z','NEG'):return x.split()[-1]
 return 'other'
def solve(src,dst):
 src,dst=Path(src),Path(dst);dst.mkdir(exist_ok=True)
 shutil.copyfile(src/'submission.npz',dst/'submission.npz')
 for file in sorted(src.glob('*.kmb')):
  c=km.Circuit.from_file(str(file));lines=str(c).splitlines()
  out=[]
  for k,g in groupby(lines,kind):
   g=list(g)
   if k=='linear':
    while True:
     temp=reduce_linear(g)
     if len(temp)==len(g):break
     g=temp
   elif k!='other':g=phases(g)
   out.extend(g)
  new=km.Circuit('\n'.join(out)+'\n')
  print(file.name,len(c),len(new),c.reaction_depth(),new.reaction_depth(),flush=True)
  new.to_file(str(dst/file.name),format='kmb')
if __name__=='__main__':solve(*sys.argv[1:])
