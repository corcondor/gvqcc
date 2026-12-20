from cone26 import *
import two
A,w,err,tol=load()
for k in (1,2,3):
 verify(A,w,err,tol,k,json.loads(Path(f'dual26_{k}.json').read_text()))
decide(A,w,err,tol)
two.A=A
for b,(J,y) in zip((2,1),two.optimized(A,w,err,tol)):two.test(J,y,b)
