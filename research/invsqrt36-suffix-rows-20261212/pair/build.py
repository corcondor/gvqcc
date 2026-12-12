"""InvSqrt final pair direct arithmetic. Original builder Syed Asad Ali. See NOTICE."""
import kickmix,sys
LO,HI=21338,21505
def tape(p):return str(kickmix.Circuit.from_file(str(p))).splitlines()
def guard(i,g):
 return [f'PUSH_CONDITION if b{i}']+g+['POP_CONDITION']
def inv(i,g):
 return [f'BIT_INVERT b{i}']+guard(i,g)+[f'BIT_INVERT b{i}']
F=[None,26,35,1,16,27,34,21,18,7,8,9,14,15,23,31]
def z(*terms):
 out=[]
 for t in terms:
  if not t:out.append('NEG')
  elif isinstance(t,int):out.append(f'Z q{F[t]}')
  else:out.append(('CZ' if len(t)==2 else 'CCZ')+' '+ ' '.join(f'q{F[i]}'for i in t))
 return out
def equations():
 return [
 ([1,2],[1,3],[0,3,4]),
 ([3,4],[9],[0,3,4,5,6,9]),
 ([5,6],[3,5,10],[7]),
 ([3],[11],[3]),
 ([6,7],[6,11],[3,5,6,7,8,12]),
 ([5,12],[5,13],[3,13]),
 ([3],[14],[0,3,5,14]),
 ]

def make():
 W=[None,26,35,31,16,27,34,21,18,7,8,9,14,15,1,23]
 s=['CX q31 q1','X q1']
 eqs=equations()
 def lin(v,k):return [(f'CX q{W[i]} q{k}' if i else f'X q{k}')for i in v]
 for i,(a,b,r)in enumerate(eqs,9):
  target=W[i]
  ca=lin(a,25)if len(a)>1 else []
  cb=lin(b,30)if len(b)>1 else []
  t=25 if ca else W[a[0]];u=30 if cb else W[b[0]]
  s+=ca+cb+[f'CCX q{t} q{u} q{target}']+cb[::-1]+ca[::-1]+lin(r,target)
 s+=['CX q26 q35','X q35','CX q26 q31','X q31','CX q26 q16','CX q27 q34','CX q26 q14']
 # Source wires for final coordinates F[1..15].
 at=[None,31,35,1,7,23,8,9,15,16,34,14,27,26,21,18]
 for i in range(1,16):
  j=at.index(F[i])
  if i!=j:
   s.append(f'SWAP q{at[i]} q{at[j]}')
   at[i],at[j]=at[j],at[i]
 def erase(i,b,*terms):
  return [f'HMR q{F[i]} b{b}']+guard(b,z(*terms))
 s+=erase(15,2104,0,1,7,8,11,12,(5,7),(7,14),(12,14))
 s+=erase(14,2105,7,10,(1,6),(6,10),(10,12),(10,13))
 s+=['HMR q15 b2106']
 s+=guard(2106,['CX q27 q18','CCX q21 q18 q15','CX q27 q18']+
          z(0,1,3,13,(4,8),(4,12),(4,13),(5,8),(6,8),(6,12),(6,13))+
          ['CX q18 q15','CX q14 q15','CCZ q16 q34 q15','CX q14 q15','CX q18 q15'])
 s+=erase(12,2107,0,3,5,7,(1,8),(3,7),(3,8),(8,11))
 s+=['HMR q9 b2142']
 s+=guard(2142,z(0,1,(3,7),(5,7))+guard(2106,z(13,(5,13)))+inv(2106,z((7,8),(5,7,8))))
 s+=guard(2106,['HMR q15 b2143']+guard(2143,z((7,5),(7,8))))
 s+=erase(10,2144,1,6,9,(1,4),(4,9))
 s+=erase(9,2145,0,2,4,(1,2))
 return s
def build(p,r):
 a=tape(p)
 b=a[:LO+23]+make()+a[HI+23:]
 kickmix.Circuit('\n'.join(b)+'\n').to_file(str(r),format='kmb')
 assert tape(r)==b
if __name__=='__main__':build(*sys.argv[1:])

