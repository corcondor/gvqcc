from screen import *
ops=parsed('small.ops')
ix={21889,21895,8252,8255}
full=range(1,N+1)
def go(xs, seed):
 h=replay(ops,xs,seed,ix)
 vals={}
 for i,pairs in [(21889,[(8,29),(10,29),(13,29),(17,29),(28,29),(29,29),(29,33)]),(21895,[(8,12)])]:
  w,g,*_=h[i];v=prod(w,ops[i][1]); vals[i]=[]
  for p in pairs:
   d=((prod(w,p)^v)&g)
   vals[i].append([p,d.bit_count(),xs[(d&-d).bit_length()-1] if d else None])
 for i,j in [(21889,21895),(8252,8255)]:
  w,g,*_=h[i];vv,*_=h[j];d=(prod(w,ops[i][1])^prod(vv,ops[j][1]))&g
  vals[f'{i}->{j}']=[d.bit_count(),xs[(d&-d).bit_length()-1] if d else None]
 return vals
for xs,seed in [(range(1,300001),909),(full,392),(full,-1)]:
 print(json.dumps({'n':len(xs),'seed':seed,'tests':go(xs,seed)}),flush=True)
