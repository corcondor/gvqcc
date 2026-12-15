from kq599Build import *
import kq485 as rr
hit=json.loads(Path('kq724_main.json').read_text());U={int(k):v for k,v in hit['U'].items()};D=hit['D'];T=hit['T']
def head725(k):
 h=['CX q31 q9',k[843]]
 for i in range(844,7132):
   if 1240<=i<=1246 or 1345<=i<=1351:continue
   if i==4161:
      for d in V:
         if d==9:continue
         h.append(f'CX q9 q{d}')
         if d==18:h.append('Z_POW q18 1.5')
      h.append('HMR q9 b1657')
   if i==4555:
      h.append('SWAP q21 q30');continue
   if i==4623:
      h+=[f'CX q21 q{t}'for t in T]+['HMR q21 b290']
   if i in J or i in U or i in(1239,1344):
      g,a,b,t=k[i].split();assert g=='CCX'
      target={1239:'q35',1344:'q8'}.get(i,t)
      assert i not in U or i>=1352
      mc=[f'CX q9 {w}' for w,j in zip((a,b),J.get(i,[0,0]))if j]
      car=30 if i<4555 else 21
      rc=[f'CX q{car} {w}'for w,j in zip((a,b),U.get(i,[0,0]))if j]
      if rc:assert f'q{car}'not in (a,b,t)
      h+=mc
      if i==3867:h+=['Z_POW q15 0.25']
      h+=rc+[f'CCX {a} {b} {target}']+rc[::-1]+mc[::-1]
      if t!=target:h+=[f'CX {a} {target}',f'CX {b} {target}']
   else:h.append(k[i])
 return h
def getpulse(k,head):
 xx=list(range(1,64))
 rr.K=k[:843]+head+['X q15']
 for i,g,p,h,q,b in rr.replay(xx,0,len(rr.K)-1):
    if i==len(rr.K)-1:bef=q[:]+[CHI]
 rr.K=k
 for i,g,p,h,q,b in rr.replay(xx,0,7299):
    if i==7299:post=q[:]+[CHI]
 before=bef[:]
 for j in (14,15,18):before[j]=post[j]=0
 pm=[j for j,(x,y)in enumerate(zip(before,post))if (x^y)&M]
 print('pm',pm)
 after=[x^(M if i in pm else 0)for i,x in enumerate(before)]
 print('deltaR',[(k,hex(x^y))for k,(x,y)in enumerate(zip(after,post))if x^y])
 assert all(not ((a^b)&~R)for a,b in zip(after,post))
 u,d,e=(0x8ac2a0ba7,0x81d7a,0x4210e15)
 assert dot(u,before)==dot(u,after) and dot(u,before)&dot(d,before)==M and dot(u,after)&dot(e,after)==R
 return pm,u,d,e
def choose(before,after):
    low=32767
    col=[(v&low)|((w&low)<<15)for v,w in zip(before,after)]
    a,F=linear(col,(1<<30)-1)
    assert a!=None
    assert all(linear([x&low for x in U],t)[0]!=None for U,t in ((before,7),(after,R)))
    d={};basis=[]
    for f in F:
       z=dot(f,before)
       while z and z.bit_length()in d:
          x,y=d[z.bit_length()];z^=x;f^=y
       if z:d[z.bit_length()]=(z,f);basis.append(f)
    print('S basis',len(basis),flush=True)
    u=a
    for i in range(1<<len(basis)):
       if i:u^=basis[(i&-i).bit_length()-1]
       z=dot(u,before)
       if z.bit_count()>29:continue
       d=linear([x&z for x in before],7)[0]
       if d==None:continue
       e=linear([x&z for x in after],R)[0]
       if e==None:continue
       print('found',i,z.bit_count())
       return u,d,e
    raise Exception("unsat S")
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
def make(src,dst):
 assert sha(src)==PARENT
 k=['']+read(src);head=head725(k);pm,u,d,e=getpulse(k,head)
 print('pulses',hex(u),hex(d),hex(e),flush=True)
 Q=[{0:plane(i)}for i in range(22)]+[{}for _ in range(14)]
 B=[{}for _ in range(6112)]
 Q,B,*_=replace(k[1:843],Q,B,842)
 tail=pulse(14,18,u)+pulse(18,15,d)+[f'CX q15 q{j}'for j in pm]+['Z q35 if b291']
 cleanup=['HMR q15 b479','CZ q14 q17 if b479']+pulse(18,15,e)+['HMR q18 b480']
 cleanup+=[('CZ q14 q%d if b480'%i if i<36 else 'Z q14 if b480')for i in indices(u)]
 cleanup+=k[7299:7305]+[f'CX q15 q{j}'for j in D]+k[7306:7313]+k[7314:7355]
 l,bs,fs,rs,vs,*_=replace(k[843:7355],Q,B,0)
 qfix,bfix,*_=replace(head+tail,Q,B,0)
 a,ba,fa,ra,va,*_=replace(head+tail+cleanup,Q,B,0)
 print('data',[(i,v.get(0,0).bit_count(),hex(v.get(0,0)&CHI))for i,z in enumerate(a)if (v:=add(z,l[i]))])
 assert l==a and qfix[15]=={0:M} and a[15]=={0:R}
 diff=add(fs,fa);print('signs',len(diff),'types',sorted(set((x.bit_count(),z.bit_length())for x,z in diff.items())))
 assert all(not z&~(M|R) and x.bit_count()<=1 for x,z in diff.items())
 fm=zcost(qfix,bfix,diff,M,15);fr=zcost(a,ba,diff,R,15)
 print('fix gates',len(fm),len(fr))
 ops=k[1:843]+head+tail+fm+cleanup+fr+k[7355:8834]+['Z_POW q18 0.5']+k[8834:8913]+['Z_POW q1 1.75']+k[8913:]
 orig=['']+read('child599.kmb')
 for m,beta in [(9911,8834),(9991,8913)]:
    print('anchor',m,beta,orig[m+1],k[beta])
    assert orig[m+1]==k[beta]
 out=km.Circuit('\n'.join(ops)+'\n')
 out.to_file(dst,format='kmb');assert read(dst)==ops
 print('candidate',sha(dst),len(out),out.operation_statistics().num_toffoli_like,out.num_qubits,out.reaction_depth())
if __name__=='__main__':make(*sys.argv[1:]if len(sys.argv)>1 else ('child484.kmb','child726.kmb'))

