"""Three adder version for use on early36.kmb. See compact.py and project NOTICE."""
from fuse import EARLY, check, count
import hashlib, json, kickmix
from compact import patch, cx, ccx, cz, hm, when, phase, z, triple, erase, carry
import compact as C
def generic(N,Y,ctrl,A0,pre,D0,M,firstbit):
 # a0 initial offset q35; d0 includes x⊕b
 C.D=D0; C.A=[35,16,34,21,18,1,27][:N]
 d=D0[-1];a=C.A[-1];x,y,w=Y;coin=firstbit
 def new():
  nonlocal coin
  coin+=1;return coin
 def gen0():
  return [cx(pre,35),ccx(35,D0[0],x),cx(pre,35),cx(pre,x)]
 def rem0():
  b=new();return [cx(pre,x),hm(x,b)]+phase([cz(35,D0[0]),cz(pre,D0[0])],b)
 def gen(j,t,p):return [cx(p,D0[j])]+carry(j,t,p)+phase([z(t)],M+j)
 def genFin(t,p,extra):
  return gen(N-1,t,p)+[cx(A0,7),cx(t,7)]+extra+[z(A0),cz(A0,7),z(t),cz(A0,t),cz(7,t)]+erase(N-1,t,p,new())
 def dirFin(p,extra):
  return [cx(p,d),cx(p,a)]+phase([z(p),cz(a,d)],M+N-1)+[cx(p,7),cx(A0,7),ccx(a,d,7),cx(p,a)]+extra
 def kill(t):
  b=new()
  return [hm(t,b)]+when(b,gen0()+carry(1,y,x)+[z(y),cz(34,D0[2]),cz(D0[2],y)]+erase(1,y,x,new())+rem0())
 common=[cx(pre,D0[0])]+gen0()+phase([z(x)],M)+gen(1,y,x)
 skip=['NEG if b1180'] if N==6 else ['Z q27 if b1180']
 if N==6:
  no=rem0()+gen(2,x,y)+gen(3,w,x)+erase(2,x,y,new())
  no+=gen(4,x,w)+dirFin(x,skip)+erase(4,x,w,new())
  b=new();no+=[hm(w,b)]+triple(3,y,b)
  b=new();no+=[hm(y,b)]+when(b,gen0()+[z(x),cz(C.A[1],D0[1]),cz(D0[1],x)]+rem0())
  yes=gen(2,w,y)+erase(1,y,x,new())+rem0()+gen(3,x,w)+gen(4,y,x)+erase(3,x,w,new())
  yes+=genFin(x,y,skip)
  b=new();yes+=[hm(y,b)]+triple(4,w,b)+kill(w)
 elif N==5:
  no=rem0()+gen(2,x,y)+gen(3,w,x)+dirFin(w,skip)+erase(3,w,x,new())+erase(2,x,y,new())
  b=new();no+=[hm(y,b)]+when(b,gen0()+[z(x),cz(C.A[1],D0[1]),cz(D0[1],x)]+rem0())
  yes=rem0()+gen(2,x,y)+gen(3,w,x)+erase(2,x,y,new())+genFin(x,w,skip)
  b=new();yes+=[hm(w,b)]+triple(3,y,b)
  b=new();yes+=[hm(y,b)]+when(b,gen0()+[z(x),cz(C.A[1],D0[1]),cz(D0[1],x)]+rem0())
 out=common+[f'BIT_INVERT b{ctrl+1}',f'BIT_INVERT b{ctrl+1} if b{ctrl}']+when(ctrl+1,no)+when(ctrl,yes)+[cx(a,d) for a,d in zip(C.A,D0)]
 return out
def patches(s):
    """Patch offsets refer to early36 before any interval modification."""
    old_a, old_d=C.A,C.D
    try:
        first=patch(s)
        second=(12247,12527,generic(6,[15,30,14],1266,27,10,[33,12,20,8,26,23],333,1268))
        third=(12671,12878,generic(5,[9,30,14],1318,1,33,[12,20,8,26,23],327,1320))
        return [first,second,third]
    finally:
        C.A,C.D=old_a,old_d

if __name__=='__main__':
    assert hashlib.sha256(EARLY.read_bytes()).hexdigest()=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
    orig=str(kickmix.Circuit.from_file(str(EARLY))).splitlines()
    s=orig[23:];r=s.copy()
    changes=patches(s)
    for a,b,gates in reversed(changes):r[a:b]=gates
    k=kickmix.Circuit('\n'.join(orig[:23]+r)+'\n')
    k.to_file('shorter.kmb',format='kmb')
    reread=str(kickmix.Circuit.from_file('shorter.kmb')).splitlines()
    assert orig[:23]+r==reread
    data=count('shorter.kmb')
    assert data['sha256']=='46793531690981065dbe8cb5187846b035fcee453e868191b29698bba31bbe3e'
    data.update(reaction_depth=k.reaction_depth(),equivalence=check(s,reread[23:],11489,12878),
                baseline=count(str(EARLY)),baseline_reaction_depth=kickmix.Circuit.from_file(str(EARLY)).reaction_depth(),
                windows=[dict(start=a,end=b,replacement_len=len(G)) for a,b,G in changes])
    assert data['mean_paid']==data['baseline']['mean_paid']==1422.1875
    print(json.dumps(data,indent=2))
