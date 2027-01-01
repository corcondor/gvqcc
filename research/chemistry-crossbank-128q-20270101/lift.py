from group import *
def lift(st,z,edits=()):
 meta,R,G,U=st;lo=meta['ordinary']
 def restricted(x):
  return (parityrow(x,lo)<<75)|sum((((x>>(16*h))^x)&1)<<(h-1) for h in range(1,76))
 B,K=maketable(map(restricted,U))
 assert len(B)==87
 Z=basis([MASK]+[comb(U,m) for m in K])
 def section(l,h):
  r,v=reduce(B,(l<<75)|int(h,16));assert not r
  return comb(U,v)
 # Ignore the constraint that coefficient of z_i*z_j is a determinant.
 # Work modulo U + span(Z*Z), independently for each output.
 C=maketable(U+[x&y for x,y in itertools.combinations(Z,2)])[0]
 def project(x):
  for j in sorted(C,reverse=True):
   if x>>j&1:x^=C[j][0]
  return x
 E=0;V=[]
 for a,m in edits:E^=outer(project(1<<a),m)
 for a,b,s in G:E^=outer(project(a&b),s)
 for i,(la,lb,s) in enumerate(z['low_output']):
  a=section(lb,z['high'][2*i]);b=section(la,z['high'][2*i+1])
  E^=outer(project(a&b),s)
  for v in (a,b):
   for x in Z:
    q=project(v&x)
    if q:V.append(outer(q,s))
 M={}
 for v in V:put(M,v)
 return dict(bank=z['bank'],restricted=len(B),extension=len(Z),quotient=len(C),variables=len(V),rank=len(M),augmented=len(M)+int(put(M,E)[0]))
def outer(x,s):
 return sum(x<<(1219*j) for j in bits(s>>11))
if __name__=='__main__':
 w,T=data('cbopt');log=[]
 for z in json.loads(Path('cross/swaps.json').read_text()):
  res=lift(T[z['bank']],z)
  print(res,flush=True);log.append(res)
 Path('cross/lift.json').write_text(json.dumps(log,indent=1))
