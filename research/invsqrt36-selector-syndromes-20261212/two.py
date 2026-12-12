"""Five selector products, branch-dependent prefix recovery. Derived from Syed Asad Ali's InvSqrt."""
from pathlib import Path
import kickmix,sym
from expected import count
from fixdata.layout import guard as on, product,pulse
raw=str(kickmix.Circuit.from_file('flex36.kmb')).splitlines()
s=raw[23:]
def bit(j,k=None):return [f'BIT_INVERT b{j}'+('' if k==None else f' if b{k}')]
def off(j,r):return bit(j)+on(j,r)+bit(j)
def measure(i,j):return [f'HMR q{i} b{j}']
def z3(a,b,c,j):
 return [f'X q{a}',f'X q{b}',f'CCZ q{a} q{b} q{c} if b{j}',f'X q{b}',f'X q{a}']
def prefix():
 return (product([13],[28],25)+product([13],[17,29],9)+product([17],[28],31)
 +product([13],[17,31],30)+product([17],[13,29],8)+pulse([8],9)+pulse([8],30))
def tail():
 # q31=f0+f3, q29=f0+f5, q17=f0+f8. q24 is blank.
 p=s[19860:19884]
 # q24 is currently zero, add f0 for all affected pure selector phases.
 for j in [16,17,1618,519,520,528]:
  p+=[f'CZ q9 q31 if b{j}',f'Z q9 if b{j}']
 p+=pulse([29],17)+pulse([31],29)
 # q31=f0+f3 q29=f3+f5 q17=f5+f8.
 # q24=f5 if needed, else zero. b2400 = not yet materialized.
 create=product([8],[17,36],24)+bit(2400)
 def request(j):return on(j,on(2400,create))
 p+=bit(2400)
 # HMR f0+f3; f3 = f4 * (1 + f3+f5).
 p+=measure(31,2410)+z3(3,0,9,2410)+on(2410,['Z q25','CZ q25 q29'])
 p+=measure(9,2411)+z3(19,4,30,2411)
 p+=measure(30,2412)+request(2412)+pulse([24],29)+z3(5,6,29,2412)+pulse([24],29)
 p+=measure(29,2413)+z3(11,2,25,2413)+on(2413,['Z q8','CZ q8 q17'])
 p+=measure(25,2414)+request(2414)+z3(33,10,24,2414)
 # Materialized case: measure f5 and f8 individually. Otherwise measure f5+f8.
 p+=off(2400,pulse([24],17)+measure(24,2415)+z3(20,12,8,2415))
 p+=on(2400,measure(17,2420)+z3(20,12,8,2420))
 p+=measure(8,2416)+z3(35,26,28,2416)+measure(28,2417)
 p+=off(2400,z3(34,16,17,2417)+measure(17,2418)+z3(18,21,13,2418))
 # f8*(m5+m7*r7), r7=(1+q34)(1+q16), f8=f9*r8
 v=product([34,36],[16,36],8)+product([18,36],[21,36],9)
 v+=['X q8 if b2420','CCZ q8 q9 q13','X q8 if b2420']
 for a,b,c,d in [(34,16,8,2421),(18,21,9,2422)]:
  v+=measure(c,d)+on(d,[f'X q{a}',f'X q{b}',f'CZ q{a} q{b}',f'X q{b}',f'X q{a}'])
 p+=on(2400,on(2417,v)+off(2417,z3(18,21,13,2420)))
 return p
def make():
 import json
 sites=json.loads(Path("split.json").read_text())
 p=prefix()+bit(2401,520)+bit(2401,528)+bit(2402,526)+bit(2402,528)
 for i in range(19392,19860):
  for j,where in enumerate(sites,2401):
   for k,r in where:
    if k==i:p.append(f"{r} if b{j}")
  p.append(s[i])
 return p+tail()
def run():
 p=make()
 u=sym.State();u.apply(s[:19386]);a=u.fork();b=u.fork()
 a.apply(s[19386:19938],True);b.apply(p,True)
 print('differences',[(j,len(x),len(y))for j,(x,y)in enumerate(zip(a.q,b.q))if x!=y],len(a.sign),len(b.sign),len(sym.add(a.sign,b.sign)))
 for k,v in list(sym.add(a.sign,b.sign).items())[:8]:print(k,v.bit_count())
 assert a.q==b.q and a.sign==b.sign and a.rot==b.rot and a.stack==b.stack
 assert len(b.hmr)==len(set(b.hmr))
 different={k for k in a.bits.keys()|b.bits.keys() if a.bits.get(k)!=b.bits.get(k)}
 assert not different.intersection(' '.join(s[19938:]).split())
 print('PASS all',sym.N,'inputs, every outcome, all wires, phases, live classical bits and stack')
 rows=raw[:23]+s[:19386]+p+s[19938:]
 fn='split36.kmb'
 kickmix.Circuit('\n'.join(rows)+'\n').to_file(fn,format='kmb')
 assert str(kickmix.Circuit.from_file(fn)).splitlines()==rows
 print(count(fn))
 Path('split.ops').write_text('\n'.join(p)+'\n')
if __name__=='__main__':run()
