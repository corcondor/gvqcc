from build import *
import sym
def verify(p,c):
 A=tape(p)[23:];B=tape(c)[23:]
 assert A[:LO]==B[:LO] and A[HI:]==B[HI+len(B)-len(A):]
 st=sym.State();st.apply(A[:LO]);a=st.fork();b=st.fork()
 a.apply(A[LO:HI],True);b.apply(B[LO:HI+len(B)-len(A)],True)
 for i in range(36):
  if a.q[i]!=b.q[i]:print(i,[(k,v.bit_count()) for k,v in sym.add(a.q[i],b.q[i]).items()])
 print('sign',[(k,v.bit_count())for k,v in sym.add(a.sign,b.sign).items()])
 print('coins',a.hmr,b.hmr)
 assert a.q==b.q and a.sign==b.sign and a.stack==b.stack and a.rot==b.rot
 for s in [a,b]:assert len(s.hmr)==len(set(s.hmr))
 bad={k for k in a.bits.keys()|b.bits.keys() if a.bits.get(k)!=b.bits.get(k)}
 assert not bad & set(' '.join(A[HI:]).split())
 print('PASS',sym.N,'dead',sorted(bad))
if __name__=='__main__':verify(*sys.argv[1:])
