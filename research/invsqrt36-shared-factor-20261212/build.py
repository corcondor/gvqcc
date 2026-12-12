"""Original InvSqrt builder Syed Asad Ali. See NOTICE."""
from solve import *
from expected import count
from sym import State
def product(u,L,t):
 p=next(i for i in L if i!=36)
 cx=[f'CX q{i} q{p}' if i!=36 else f'X q{p}' for i in L if i!=p]
 assert p!=u and t not in L
 return cx+[f'CCX q{u} q{p} q{t}']+cx[::-1]
def sign(u,L,b):
 return [(f'CZ q{u} q{j}' if j!=36 else f'Z q{u}')+f' if b{b}' for j in L]
def make(cols):
 l0,e0,l1,e1,l2,l3,e2,fix=cols
 r=raw[23:]
 mid=r[6624:7078]+product(14,l0,18)+product(18,l1,15)+r[7105:7114]+sign(18,e1,478)
 mid+=product(18,l2,15)+[r[7128]]+r[7139:7191]+sign(18,e2,479)
 mid+=product(18,l3,15)+sign(15,fix,479)+[r[7236]]+sign(14,e0,480)+[r[7250],'CX q3 q16']
 return mid
def build():
 r=raw[23:]
 cols=json.loads(Path('selector.json').read_text())['columns']
 m=make(cols);old=r[6609:7257]
 print(len(old),len(m),Counter(x.split()[0] for x in old),Counter(x.split()[0] for x in m))
 state=State();state.apply(r[:6609]);a=state.fork();b=state.fork()
 a.apply(old,True);b.apply(m,True)
 for x in ['q','bits','stack','rot','hmr','sign']:
  assert getattr(a,x)==getattr(b,x),x
 print('Symbolic PASS',a.hmr)
 path='nested36.kmb'
 new=raw[:23]+r[:6609]+m+r[7257:]
 kickmix.Circuit('\n'.join(new)+'\n').to_file(path,format='kmb')
 assert str(kickmix.Circuit.from_file(path)).splitlines()==new
 for f in ['tree36.kmb',path]:print(count(f))
if __name__=='__main__':build()
