from pathlib import Path
from itertools import groupby,combinations
import kickmix as km
import shutil,json
light=(2,3,4,6,8,9,10,12,13,14)
def cx(i,j):return f'CX q{i} q{j}'
def cc(i,j,k):return f'CCX q{i} q{j} q{k}'
def transform(seq,n):
 a=[1<<i for i in range(n)]
 for i,j in seq:a[j]^=a[i]
 return a
import subprocess,multiprocessing,random
def shorten(lines):
 blocks=[(t,list(g))for t,g in groupby(lines,lambda l:l.startswith('CX '))]
 todo=[];items=[]
 for j,(typ,raw) in enumerate(blocks):
  if not typ or len(raw)<80:continue
  edges=[tuple(int(x[1:])for x in l.split()[1:])for l in raw]
  wires=sorted(set(i for e in edges for i in e));n=len(wires)
  if len(raw)<2*n:continue
  inv={i:j for j,i in enumerate(wires)}
  gates=[(inv[a],inv[b]) for a,b in edges]
  todo.append(' '.join(map(str,[n,len(raw)]+[a for e in gates for a in e])))
  items.append((j,gates,wires))
 r=subprocess.run(['./linear'],input='\n'.join(todo),text=True,capture_output=True,check=True)
 assert len(r.stdout.splitlines())==len(items)
 for line,(j,gates,wires) in zip(r.stdout.splitlines(),items):
  m,*v=map(int,line.split());new=list(zip(v[::2],v[1::2]))
  assert len(new)==m and transform(gates,len(wires))==transform(new,len(wires))
  blocks[j]=True,[cx(wires[a],wires[b])for a,b in new]
 return [x for t,g in blocks for x in g]
def reorder(s,k):
 # q46..51 are the six missing monomials 7,11,12,13,14,15.
 # Build dependency graphs with previously generated monomials and
 # enumerate the topological orders, including delayed q48.
 A=list(range(4))+[17,24,31,38,45]+list(range(46,52))
 weights=dict(zip(A,[1,2,4,8,3,5,6,9,10,7,11,12,13,14,15]))
 at=[i for i,x in enumerate(s) if x.startswith('CCX ')and int(x.split()[-1][1:]) in range(46,52)][:6]
 end=at[-1]+1+(4 if k!=9 else 0)
 front=s[:57];body=[x for x in s[57:end] if all(int(y[1:])in range(4,11)or int(y[1:])>=52 for y in x.split()[1:])]
 assert len(body)==end-57-(6 if k==9 else 12)
 # Verify all low bits, including the three exceptional low labels.
 def low(code):
  v={i:sum(int((w&m)==m)<<w for w in range(16))if i<46 else 0 for i,m in weights.items()}
  for x in code:
   op,*q=x.split();q=[int(j[1:])for j in q]
   if q[-1] not in v:continue
   v[q[-1]]^=v[q[0]] if op=='CX' else (v[q[0]]&v[q[1]])
  return v
 goal=low(s[57:end]);rand=random.Random(301+k)
 best=None;seen=set()
 for step in range(260):
  order=list(range(46,52));rand.shuffle(order)
  code=[];avail=A[:9];reuse=0
  for t in order:
   pairs=[(a,b)for a,b in combinations(avail,2)if (weights[a]|weights[b])==weights[t]]
   a,b=rand.choice(pairs);avail.append(t);code.append(cc(a,b,t));reuse+=int(b>=46)
  if reuse<2 or tuple(code) in seen:continue
  seen.add(tuple(code));assert low(code)==goal
  p=rand.randint(1,6)
  trial=front+code[:p]+body+code[p:]+s[end:]
  dep=km.Circuit('\n'.join(trial)+'\n').reaction_depth()
  score=(dep,-reuse,step)
  if not best or score<best[0]:best=score,trial,dict(order=order,code=code,split=p,multistage=reuse,high=len([x for x in body if x.startswith('CCX')]))
 assert best
 return best[1],best[2]
def work(k):
 name=f'angle_k_{k}.kmb';c=km.Circuit.from_file('cbopt/'+name);s=str(c).splitlines()
 info={}
 if k in light:s,info=reorder(s,k)
 o=shorten(s)
 new=km.Circuit('\n'.join(o)+'\n')
 new.to_file('crossout/'+name,format='kmb')
 a=dict(bank=k,ops=[len(c),len(new)],depth=[c.reaction_depth(),new.reaction_depth()],**info)
 print(a,flush=True);return a
if __name__=='__main__':
 Path('crossout').mkdir(exist_ok=True)
 shutil.copyfile('cbopt/submission.npz','crossout/submission.npz')
 with multiprocessing.Pool(5) as pool:res=pool.map(work,range(15))
 Path('cross/orders.json').write_text(json.dumps(res,indent=1))
