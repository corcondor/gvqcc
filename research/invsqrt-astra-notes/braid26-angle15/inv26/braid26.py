from tools26 import *
T='Z_POW q7 0.25'
S='Z_POW q7 0.5'
Td='Z_POW q7 1.75'
Sd='Z_POW q7 1.5'
E=6144
def st(k):return 6150+k
def snd(k):return 6170+k
def flag(k):return f'b{k}'
def tap(qs,g=None):
 return [('X q7' if v==36 else f'CX q{v} q7')+('' if g==None else ' if '+flag(g))for v in qs]
def choose(g,y,n):
 return guard(g,[y])+guard(-g,[n]) if g!=None else [n]
def create():
 H={i:1 for i in range(6190)}
 SS=sim(H,set(L),Ns=8192);qs=[SS[j][0]for j in L]
 A,B,C=map(list,zip(*[[q[j]for j in id3(t)]for q,t in zip(qs,L)]))
 masks=taps()
 codes=[]
 for i in range(1,len(L)):
  r,w=solve(base(qs[i]),B[i-1]^C[i-1]);assert not r
  codes.append(ix(w))
  if i<11:assert B[i-1]^C[i-1]^C[i]==B[i+1]
 return masks,codes
def emit(g,v):return v+' if b'+str(g)
def compiler(masks,codes):
 out=[]
 skip=0
 for j,line in enumerate(d):
  if j<=skip and j:continue
  if j not in L:
   out.append(line)
   continue
  k=L.index(j);a,b,c=id3(j);h=kv[k]
  assert out[-3]==f'PUSH_CONDITION if b{h}'
  head=out[-3:];del out[-3:]
  if k==2:
   out+=['BIT_INVERT b6144']+gate([-kv[0],-kv[1]],['BIT_INVERT b6144'])+gate([-kv[0],-kv[1],kv[2],2204],['BIT_INVERT b6144'])+gate([-kv[0],-kv[1],kv[2],2204,2206,2205,2203,2215],['BIT_INVERT b6144'])
  # P is stable. Under st(k-1) the second term becomes P + b[k-1] + c[k-1].
  p=sum([tap(v,st(i))for i,v in enumerate(masks[k])],[])
  D=tap(codes[k-1],st(k-1)) if k else []
  if k:
   out+=gate([h],[emit(st(k-1),f'BIT_INVERT b{snd(k)}')])
  out+=[emit(h,f'BIT_INVERT b{st(k)}')]
  if k:out+=[emit(snd(k),f'BIT_INVERT b{st(k)}')]
  # Form each XOR difference only once per pair of neighboring masks.
  if 1<=k<10:
   out+=[emit(st(i),f'BIT_INVERT b{6190+k}')for i in (k-1,k)]
  z=[]
  for v in range(37):
   ii=[i for i,m in enumerate(masks[k])if v in m]
   if len(ii)==2 and ii[1]==ii[0]+1 and ii[1]<10:
    z+=tap([v],6190+ii[1])
   else:z+=sum([tap([v],st(i))for i in ii],[])
  z+=D
  out+=z
  if k:
   tail=tap([b],snd(k-1)) if k>=2 else []
   off=tail+[emit(kv[k-1],T)]+tail[::-1]
   out+=gate(([E] if k>=2 else [])+[-h],off)
  out+=head
  ops=[]
  prev=0
  for w in (1,3,2,6,7,5,4,0):
   idx=(prev^w).bit_length()-1
   ops+=tap([[a,b,c][idx]])
   if w in (3,5):
    if k==11 and w==5:ops+=[Td]
    elif not k:ops+=[Sd]
    else:ops+=[emit(st(k),Sd),emit(snd(k),Td)]
   if w==2:ops+=choose(snd(k-1) if k>=2 else None,S,T)
   if w in (1,7):ops+=[T]
   if w==4:ops+=[emit(st(k),T)] if k<11 else [T]
   if w==6:ops+=[Td]
   prev=w
  if k>=2:out+=guard(E,ops)+guard(-E,[line])
  else:out+=ops
  # Uncompute at the end of the closed measurement branch.
  n=d.index('POP_CONDITION',j)
  skip=n
  out+=d[j+1:n+1]+z[::-1]
  if k==11:
   p+=tap([a,b],st(k))
   out+=guard(E,p+[T]+p[::-1])
 return out
if __name__=='__main__':
 out=compiler(*create())
 save('Braid26',out)
 print(e.price('Braid26.kmb',math.pi*58803291/2**64/33))
 Path('Braid26.diff').write_text('\n'.join(difflib.unified_diff(d[1:],out[1:],'R22','Braid26',lineterm='')))
