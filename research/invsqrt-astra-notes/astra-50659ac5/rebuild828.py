"""Offline deterministic builder for the 50659ac5 InvSqrt36 circuit, starting with 64c8b2f7."""
from formal581 import *
from functools import reduce
import json,random
PARENT='64c8b2f7ecf0c1775db144f781d82cb26e9bb0a9137b1625d4f7795d38186374'
CHILD='50659ac594bfea6b4bdc80ddba14ba71c2f7f462735e4a876d1d82b9fc8848d8'
M=7;R=32760;P0=127
sl=indices
K=['']+read('child726.kmb')
assert sha('child726.kmb')==PARENT
def dot(m,v):return reduce(int.__xor__,[v[j]for j in indices(m)],0)
def sample(n=4096):
    rng=random.Random(395)
    xx=sorted(set([x for x in range(1,513)]+[rng.randrange(1,N+1)for _ in range(n)]+[rng.randrange(4**(10-s),4**(11-s))for s in range(1,7) for _ in range(256)]))
    return xx
def replay(k0,xx,raw,stop=18000):
    q=[sum(((x>>j)&1)<<i for i,x in enumerate(xx))for j in range(22)]+[0]*14
    b=[0]*6112;M=(1<<len(xx))-1;u=1;st=[]
    for k,s in enumerate(k0[1:stop+1],1):
        w=s.split();g=w[0]
        if g in ('APPEND_TO_REGISTER','REGISTER'):continue
        h=u
        if 'if'in w:h&=b[int(w[-1][1:])];w=w[:-2]
        if g=='PUSH_CONDITION':st.append(u);u=h;continue
        if g=='POP_CONDITION':u=st.pop();continue
        if g=='Z_POW':continue
        p=[int(x[1:])for x in w[1:]]
        yield k,g,p,h,q,b
        if not h:continue
        if g=='BIT_INVERT':b[p[0]]^=1
        if g=='HMR':q[p[0]]=0;b[p[1]]=(raw>>p[1])&1
        if g=='X':q[p[0]]^=M
        if g=='CX':q[p[1]]^=q[p[0]]
        if g=='CCX':q[p[2]]^=q[p[0]]&q[p[1]]
        if g=='SWAP':i,j=p;q[i],q[j]=q[j],q[i]
        if g=='CSWAP':i,j,l=p;v=q[i]&(q[j]^q[l]);q[j]^=v;q[l]^=v
def basis(xs):
    d={}
    for i,x in enumerate(xs):
        m=1<<i
        while x and x.bit_length()-1 in d:
            z,f=d[x.bit_length()-1];x^=z;m^=f
        if x:d[x.bit_length()-1]=x,m
    return d
def lookup(d,v):
    b=0
    while v and v.bit_length()-1 in d:
        y,h=d[v.bit_length()-1];v^=y;b^=h
    return None if v else b
def axes(x):
    return None if x is None else tuple(sl(x))
def tr(k,xx,times):
 d={}
 for i,g,p,h,q,b in replay(k,xx,0,max(times)):
    if i in times:d[i]=q[:]
 return d
def overlap(k,xx,raw,ts):
 assert raw==0
 return {j:y+[(1<<len(xx))-1]for j,y in tr(k,xx,ts).items()}
def linear(cols,t):
 d={};ns=[]
 for j,w in enumerate(cols):
    m=1<<j
    while w and w.bit_length()in d:
        x,y=d[w.bit_length()];w^=x;m^=y
    if w:d[w.bit_length()]=w,m
    else:ns.append(m)
 b=0
 while t:
    if t.bit_length()not in d:return None,ns
    x,y=d[t.bit_length()];t^=x;b^=y
 return b,ns
def zcost(q,b,diff,I,k):
    col=[v.get(0,0)&I for v in q]+[I]
    fixes=[]
    print('restr',I,'signs',sum(bool(z&I)for z in diff.values()),'all',len(diff),flush=True)
    for x,z in sorted(diff.items()):
       if not (z&I):continue
       m,_=linear(col,z&I)
       assert m!=None,(hex(z&I),indices(x))
       if x:
          j=x.bit_length()-1
          assert b[j]=={x:mask},(j,b[j].keys())
          h=f' if b{j}'
       else:h=''
       for i in indices(m):fixes.append((f'CZ q{k} q{i}' if i<36 and i!=k else 'Z q'+str(k))+h)
    return fixes
def setup(lin,inv=0,tbl=None):
 t,a=tbl
 u=sum(((x&lin).bit_count()&1)<<j for j,x in enumerate(range(1,16)))^((32767)if inv else 0)
 # marked P'=I?~parity(lin), q31=P', old q31=M, old q22=P
 z=t[235][:];old=P0;new=32767^u
 for i in (20,2,3):z[i]^=old^new
 for i in (20,2,1,31):z[i]^=new^7
 assert z[31]==new
 tq=t[4802][15]^old^new
 tflags=[tq,t[5186][18] ^ ((u^0x7f80)&(t[4802][15]^0x7f80))]
 return z,u,tflags
def mkdata(F='res821',lin=12):
 assert lin==12
 t,a=tr(K,range(1,16),[235,4802,5186,5193]),None
 z,u,tq=setup(lin,tbl=(t,a));u0=32767^u;u1=u
 keys=[json.loads(Path(F+'_%d.json'%j).read_text())for j in [0,1]]
 targets=[None]*15;Y=[]
 for j,k in enumerate(keys):
   for i,v in zip(k['S'],k['out']):targets[i]=v
 assert not None in targets
 for i in range(36):Y.append(sum(((v>>i)&1)<<j for j,v in enumerate(targets)))
 print('targets',hex(Y[9]),hex(Y[30]),hex(Y[18]))
 assert Y[30]==32767
 xx=range(1,16)
 # walk physically
 h=K[:204]+['CX q2 q3',K[204],'CX q2 q3']+K[205:213]+['CX q22 q31']+K[214:235]
 w=tr(h+['X q0'],xx,[len(h)])[len(h)]
 assert z==w,[(j,hex(v),hex(z[j]))for j,v in enumerate(w)if v!=z[j]]
 q=z[:];allmask=32767;loc={};report={}
 def flip(car,a):
    assert car!=a; h.append(f'CX q{car} q{a}');q[a]^=q[car]
 def toggles(i,y):
    c=31 if i<=844 else 9
    assert q[c]==u0 and q[30]==(allmask if i<=802 else u1),(i,hex(q[c]),hex(q[30]))
    return [k for k,x in ((c,y[0]^(y[1]and i<=802)),(30,y[1]))if x]
 def diff(i,j,desired):
    v=q[j]^desired
    assert v in (0,u0,u1,allmask),(i,j,hex(v),hex(q[j]),hex(desired))
    return toggles(i,[int(bool(v&u0)),int(bool(v&u1))]) if v else []
 def gate(g,p):
    if g=='HMR':q[p[0]]=0
    elif g=='CX':q[p[1]]^=q[p[0]]
    elif g=='X':q[p[0]]^=allmask
    elif g=='CCX':a,b,c=p;q[c]^=q[a]&q[b]
    elif g=='CSWAP':a,b,c=p;d=q[a]&(q[b]^q[c]);q[b]^=d;q[c]^=d
    elif g=='SWAP':a,b=p;q[a],q[b]=q[b],q[a]
 for i in range(235,5173):
    w=K[i].split();g=w[0];p=[int(x[1:])for x in w[1:]if x.startswith('q')]
    loc[i]=len(h)
    if i==843:
      print('q9 pre',hex(q[9]))
      for car in diff(i,9,u0):flip(car,9)
      continue
    if g=='Z_POW':report[i]=q[p[0]]
    if g not in ['CCX','CSWAP']:h.append(K[i]);gate(g,p);continue
    a,b,c=p;ps=[]
    for id,row in enumerate(keys):
       alpha,beta=row['keys'][str(i)]
       x=row['S'][0]
       ps.append([beta^((q[a]>>x)&1),alpha^(((q[b]^(q[c]if g=='CSWAP'else 0))>>x)&1)])
    f=[(r,t)for j,t in enumerate([a,b])for r in toggles(i,[o[j]for o in ps])]
    for car,t0 in f:flip(car,t0)
    h.append(K[i]);gate(g,p)
    for car,t0 in reversed(f):flip(car,t0)
 print('T terms',report,'desired',tq,'constants',hex(q[9]),hex(q[30]))
 for j in range(36):
    if j in (9,30):continue
    for car in diff(5173,j,Y[j]):flip(car,j)
 h+=['Z_POW q18 1.5','CX q9 q30'];q[30]^=q[9]
 assert q[:9]+q[10:]==Y[:9]+Y[10:] # q9 is measured next
 post=h+K[5193:];p1=tr(K,xx,[7538])[7538];p2=tr(post,xx,[len(h)+7538-5193])[len(h)+7538-5193]
 assert p1==p2
 return h,loc
def temp():
 h,loc=mkdata()
 return h+K[5193:],len(h)-5193
def rotation(m,sign):
 I=list(indices(m))
 if not I:return []
 assert I[0]<36
 q=I[0]
 p=[f'CX q{j} q{q}' if j<36 else f'X q{q}'for j in I[1:]]
 g=f'Z q{q}'if sign==4 else f'Z_POW q{q} '+{1:'0.25',7:'1.75',2:'0.5',6:'1.5'}[sign]
 return p+[g]+p[::-1]
def rot(k,offset,A=5365,B=21566):
 xx=sample(28000)
 y=overlap(k,xx,0,[A,B]);stack=y[A]+y[B]
 d=basis(stack)
 delta=[((0x7f8>>j)&1)-((0x7f80>>j)&1)-(j==2) for j in range(15)]
 f=[];g=[];rep=[]
 for bit in (1,2,4):
   v=sum((w&bit!=0)<<j for j,w in enumerate(delta))
   m=lookup(d,v);assert m!=None,(A,B,hex(v))
   a=m&((1<<37)-1);b=m>>37
   F=dot(a,y[A]);G=dot(b,y[B]);assert F^G==v
   delta=[w-bit*(((F>>j)&1)-((G>>j)&1))for j,w in enumerate(delta)]
   print('pair',A,B,'unit',bit,'xor',hex(v),'front',hex(a),axes(a),'rear',hex(b),axes(b))
   f.extend(rotation(a,bit));g.extend(rotation(b,8-bit))
   rep.append([A,B,bit,v,a,b])
 assert not any(x%8 for x in delta)
 return {A:f,B:g},rep
def main(src,dst):
 assert sha(src)==PARENT and read(src)==K[1:]
 k,o=temp()
 assert o==1514 and K[4801]=='Z_POW q15 0.25'and K[13052]=='Z_POW q1 1.75'
 assert k[210]=='Z_POW q29 1.75'and k[6219]==K[4801]
 insert,rep=rot(k,o)
 Q=[{0:plane(i)}for i in range(22)]+[{} for _ in range(14)]
 B=[{}for _ in range(6112)]
 L=7538
 q,b,p,r,v,*_=replace(K[1:L],Q,B,0)
 q1,b1,p1,r1,v1,*_=replace(k[1:L+o],Q,B,0)
 delta=add(p,p1)
 print('state change',[(i,[(indices(z),f.bit_count(),hex(f&32767))for z,f in add(u,w).items()][:4])for i,(u,w)in enumerate(zip(q,q1))if u!=w])
 print('signs',len(delta),max(v.bit_length()for v in delta.values()),'old and new angle counts',len(r),len(r1),flush=True)
 assert q==q1 and b==b1 and all(not v>>15 and x.bit_count()<=1 for x,v in delta.items())
 for t,m in [(8323,M),(9000,R)]:
   r,c,*_=replace(K[L:t],q,b,0)
   assert r[15]=={0:m}
   insert[t+o]=zcost(r,c,delta,m,15)
   print('cleanup',t,len(insert[t+o]),flush=True)
 out=[]
 for i,g in enumerate(k[1:],1):
    out+=insert.get(i,[])
    if i not in (6219,13052+o):out.append(g)
 r=km.Circuit('\n'.join(out)+'\n')
 r.to_file(dst,format='kmb');assert read(dst)==out and sha(dst)==CHILD
 print('candidate',sha(dst),len(r),r.num_qubits,r.operation_statistics().num_toffoli_like,r.reaction_depth(),flush=True)
 Path(dst).with_suffix('.metadata.json').write_text(json.dumps(dict(parent=PARENT,child=sha(dst),terms=rep,offset=o,sign_terms=len(delta),ops=len(r),depth=r.reaction_depth(),max=r.operation_statistics().num_toffoli_like),indent=2))
if __name__=='__main__':main(*sys.argv[1:]if len(sys.argv)>1 else ('child726.kmb','reproduced.kmb'))

