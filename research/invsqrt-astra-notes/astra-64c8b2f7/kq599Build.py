"""X1-X2 matched derivative: preserve the already-paid marker and fuse singleton pulses."""
from formal581 import replace,plane,mask,one,word,read,sha,km,Path,indices,add,N
from functools import reduce
import sys
PARENT='450d89f3d28aa06c991eb4b0458c2bedc40119292f04c7ecbb5c90bbe40836e7'
import json
RUL=json.loads(Path('hit596_full.json').read_text())
V=RUL['V'];J={int(k):v for k,v in RUL['J'].items()}
M=7;R=0x7ff8;CHI=(1<<63)-1
def xor(xs):return reduce(int.__xor__,xs,0)
def dot(m,vec):return xor(vec[i]for i in indices(m))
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
def pulse(a,b,w):
 L=indices(w);assert L and a not in L and b not in L and (L[0]<36)
 p=L[0]
 seq=[f'CX q{x} q{p}' if x<36 else f'X q{p}'for x in L[1:]]
 return seq+[f'CCX q{a} q{p} q{b}']+seq[::-1]
def calc(xs,idx):
 return [x.get(0,0)&CHI if i not in idx else 0 for i,x in enumerate(xs)]+[CHI]
def buildhead(k):
 # At pre-843 the only relevant low rows are x=1,2,3.
 head=['CX q31 q9',k[843]]
 for i in range(844,4161):
    if 1240<=i<=1246 or 1345<=i<=1351:continue
    if i in J or i in(1239,1344):
        u,v=J.get(i,[0,0]);g,a,b,t=k[i].split()
        assert g=='CCX'and a!='q9' and b!='q9'
        target={1239:'q35',1344:'q8'}.get(i,t)
        ctrl=[f'CX q9 {w}'for w,j in [(a,u),(b,v)]if j]
        head+=ctrl+[f'CCX {a} {b} {target}']+ctrl[::-1]
        if t!=target:head+=[f'CX {a} {target}',f'CX {b} {target}']
    else:head.append(k[i])
 assert 9 not in V
 head+=[f'CX q9 q{d}'for d in V if d!=9]
 return head+['HMR q9 b1657']+k[4161:7132]
def setup(src):
 assert sha(src)==PARENT
 k=['']+read(src)
 Q=[{0:plane(i)}for i in range(22)]+[{}for _ in range(14)]
 B=[{}for _ in range(6112)]
 Q,B,*_=replace(k[1:843],Q,B,842)
 assert Q[31]=={0:M}and not Q[9] and Q[15][0]&7==6
 head=buildhead(k)
 q0,b0,f0,r0,v0,*_=replace(k[843:7299],Q,B,0)
 q,b,f,r,v,*_=replace(head,Q,B,0)
 print('q14',hex(q[14][0]&CHI),q[14][0].bit_count(),'PARENT LUT',[(a,vv.get(0,0).bit_count())for a,_,vv in r0])
 assert q[14]=={0:CHI}and q[15]==q[18]=={}
 before=calc(q,[14,15,18]);after=calc(q0,[14,15,18])
 d=[add(x,y)for x,y in zip(q,q0)]
 print('delta',[(i,v.get(0,0).bit_count(),hex(v[0]&CHI))for i,v in enumerate(d)if v])
 assert all(not v or (not any(v) and (v[0] in (3,4,7) or i==15 and v[0]==R)) for i,v in enumerate(d))
 pm=[i for i,x in enumerate(d) if x and x[0]in (3,7)];pt=[i for i,x in enumerate(d) if x and x[0]in(3,4)]
 assert 15 not in pm+pt and not pt
 mid=[z^(4 if i in pt else 0)for i,z in enumerate(before)]
 assert all((v^(7 if i in pm else 0))==t for i,(v,t) in enumerate(zip(mid,after)))
 print('pm',pm,'pt',pt)
 return k,Q,B,head,q0,b0,f0,r0,v0,q,b,f,r,v,before,mid,after,pm,pt

def smallsol(before,after):
    # enumerate every S with support restricted to the same chi-restricted basis and action on x1..15
    low=(1<<15)-1;cols=[(v&low)|((w&low)<<15)for v,w in zip(before,after)]
    a,K=linear(cols,(1<<30)-1)
    if a is None:raise ValueError('no W')
    kk=[]
    for v in K:
        if dot(v,before):kk.append(v)
    print('kernel',len(K),len(kk))
    u0=0x287bb35ab
    def su(u):
        z=dot(u,before);return z.bit_count(),u.bit_count(),u,z
    for cnt,wt,u,z in sorted([su(a^dot(i,kk))for i in range(1<<len(kk))]):
       if z!=dot(u,after) or z&low!=low:continue
       d=linear([x&z for x in before],7)[0];e=linear([x&z for x in after],R)[0]
       if d is not None and e is not None:
           print('HIT',cnt,[hex(x)for x in (u,d,e)],hex(z))
           return u,d,e
    raise ValueError('No common support')
def headformula(src):
 k,Q,B,head,q0,b0,f0,r0,v0,q,b,f,r,v,before,mid,after,pm,pt=setup(src)
 u,d,e=0xd47d30040,0x899377f,0x922261
 assert dot(u,before)==dot(u,after) and dot(u,before)&dot(d,before)==M and dot(u,before)&dot(e,after)==R
 tail=pulse(14,18,u)+pulse(18,15,d)+[f'CX q15 q{j}'for j in pm]+['Z q35 if b291']
 cleanup=['HMR q15 b479','CZ q14 q17 if b479']+pulse(18,15,e)+['HMR q18 b480']
 cleanup+=[('CZ q14 q%d if b480'%i if i<36 else 'Z q14 if b480')for i in indices(u)]
 cleanup+=k[7299:7352]
 return k,Q,B,head,q,b,after,tail,cleanup,u,d,e

def make(src,dst):
 k,Q,B,head,q,b,after,tail,cleanup,u,d,e=headformula(src)
 l,bs,fs,rs,vs,*_=replace(k[843:7355],Q,B,0)
 qfix,bfix,*_=replace(tail,q,b,0)
 a,ba,fa,ra,va,*_=replace(head+tail+cleanup,Q,B,0)
 print('data',[(i,v.get(0,0).bit_count())for i,z in enumerate(a)if (v:=add(z,l[i]))])
 assert l==a and qfix[15]=={0:M}
 diff=add(fs,fa);print('signs',len(diff),'types',sorted(set((x.bit_count(),z.bit_count(),z.bit_length())for x,z in diff.items())))
 print('outliers',[(indices(x),z.bit_count(),hex(z&CHI))for x,z in diff.items() if z&~7 or x.bit_count()>1][:16])
 assert all(not z&~M and x.bit_count()<=1 for x,z in diff.items())
 # Causally available primitive coins checked against their current contents.
 fixes=[]
 for x,z in sorted(diff.items()):
    m,_=linear([v&M for v in after],z)
    assert m is not None
    if x:
       j=x.bit_length()-1
       assert bfix[j]=={x:mask},(j,bfix[j].keys())
       h=f' if b{j}'
    else:h=''
    for i in indices(m):fixes.append((f'CZ q15 q{i}' if i<36 else 'Z q15')+h)
 print('fix gates',len(fixes))
 ops=k[1:843]+head+tail+fixes+cleanup+k[7355:]
 edits={4293:'Z_POW q15 0.25',4636:'Z_POW q18 1.5',9909:'Z_POW q18 0.5',9988:'Z_POW q1 1.75'}
 assert len(ops)==23035+23
 depth=0
 for j,line in enumerate(ops,1):
    if j in edits:
        print('phase insertion',j,line,edits[j],'depth',depth);assert depth==0
    depth+=(line.startswith('PUSH_CONDITION'))-(line.startswith('POP_CONDITION'))
 for i,x in sorted(edits.items(),reverse=True):ops.insert(i-1,x)
 out=km.Circuit('\n'.join(ops)+'\n')
 out.to_file(dst,format='kmb')
 assert read(dst)==ops
 print('candidate',sha(dst),len(out),out.operation_statistics().num_toffoli_like,out.num_qubits,out.reaction_depth())
 print('angles P',[(u,(t[0]&255),t[0].bit_count())for u,g,t in rs],'angles C',[(u,(t[0]&255),t[0].bit_count())for u,g,t in ra])
if __name__=='__main__':make(*sys.argv[1:]if len(sys.argv)>1 else ('child484.kmb','child599.kmb'))
