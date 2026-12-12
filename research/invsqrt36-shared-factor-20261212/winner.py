"""New P, V and final output factors, and their full symbolic equivalence check.
Original InvSqrt builder Syed Asad Ali. See NOTICE."""
from merge import *
def change(p):
 # Form P' with the extra control G, then exchange the representation of U and V.
 a=p[15750:15764]+['CX q9 q15',p[15764],'CX q9 q15']+p[15765:15769]+['CX q15 q30']
 v=['CX q9 q30','CX q11 q30','CX q8 q30','CX q14 q15','CX q8 q15']
 a+=v+['CCX q30 q15 q7']+v[::-1]+p[15780:15784]
 # (r+s+G+U')(y+s+G+U'+V') + (1+e+U')(s+G+U'+V')
 outer=['CX q30 q14','X q14','CX q8 q30','CX q9 q30']
 left=['CX q30 q2','CX q30 q11','CX q7 q11']
 a+=outer+left+['CCX q2 q11 q15']+left[::-1]+['CX q7 q30','CCX q14 q30 q15','CX q7 q30']+outer[::-1]+p[15796:15799]
 a+=['Z q24','CZ q8 q11','CZ q11 q14','CZ q20 q8','CZ q20 q24','CZ q20 q9','CZ q20 q30','CZ q24 q30','CZ q9 q30']
 a+=p[15823:15826]+p[15828:15835]+['CZ q14 q9']+p[15837:15880]+[p[15881]]+p[15883:15894]+[p[15895],p[15897]]+p[15901:15905]
 return a
def improve():
 p=kickmix.Circuit.from_file('combined36.kmb').__str__().splitlines()[23:]
 z=kickmix.Circuit.from_file('joint36.kmb').__str__().splitlines()[23:]
 assert p[15750:]==z[15750-55:]
 m=change(p)
 a=State();a.apply(p[:15750]);b=a.fork()
 a.apply(p[15750:16045],True);b.apply(m+p[15905:16045],True)
 for x in ('q','sign','stack','hmr','rot'):
  if getattr(a,x)!=getattr(b,x):
   if x=='sign':
    import sym
    print([(str(k),v.bit_count())for k,v in sym.add(a.sign,b.sign).items()][:10])
   else:print(x,[i for i,(u,v) in enumerate(zip(getattr(a,x),getattr(b,x))) if u!=v])
   raise AssertionError(x)
 diff=sorted(k for k in a.bits.keys()|b.bits.keys() if a.bits.get(k,{})!=b.bits.get(k,{}))
 assert not any(k in z.split() for k in diff for z in p[16045:])
 print('proof PASS, dead classical differences:',diff,flush=True)
 new=raw[:23]+z[:15750-55]+m+p[15905:]
 path='rank36.kmb'
 kickmix.Circuit('\n'.join(new)+'\n').to_file(path,format='kmb')
 assert str(kickmix.Circuit.from_file(path)).splitlines()==new
 for f in ['combined36.kmb',path]:print(count(f))
if __name__=='__main__':improve()
