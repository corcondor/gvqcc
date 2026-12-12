from coordinates import *
import kickmix,re,sys,sym
from expected import count
lo=19596;hi=20116
def guard(i,seq):return [f'PUSH_CONDITION if b{i}']+seq+['POP_CONDITION']
def inverse(i,seq):return [f'BIT_INVERT b{i}']+guard(i,seq)+[f'BIT_INVERT b{i}']
def pulse(i,ids):
 assert i not in ids
 return [f'CX q{j} q{i}' if j!=36 else f'X q{i}' for j in ids]
def controls(factors,op='CCX',target=None):
 # Gaussian pivots for simultaneous linear controls, then undo them
 pre=[];used=[];usedforms=[]
 for form in map(set,factors):
  j=min(form-set(used+[36]))
  for h,v in usedforms:
   if h in form:form^=v;form.add(h)
  usedforms.append((j,set(form)))
  pre+=pulse(j,sorted(form-{j}));used.append(j)
 return pre+[op+' '+' '.join('q'+str(k)for k in used+([]if target==None else [target]))]+pre[::-1]
def phase(reg,t,cc=None):
 ids=list(reg)
 out=[]
 if cc:
  a,b,c=[xorlist([reg[k]for k in tag],list(range(len(tag))))for tag in cc]
  t^=a&b&c
  out+=controls(cc,'CCZ')
 m=mat(quad(list(reg.values())))[0]
 code=solve(m,t)
 assert code!=None,('sign not representable',ids)
 pairs=[(u,v)for i,u in enumerate(ids)for v in ids[i:]]
 for h in vec(code):
  u,v=pairs[h]
  if u==v or 36 in (u,v):
   w=v if u==36 else u
   out+=['NEG' if w==36 else f'Z q{w}']
  else:out+=[f'CZ q{u} q{v}']
 return out
def sub(seq,m):
 return [re.sub(r'q(\d+)',lambda v:'q'+str(m.get(int(v[1]),int(v[1]))),r)for r in seq]
def make():
 p=tape
 B=cs[19641]
 P={k:A[k]for k in qa+[8,9,24,25]}
 out=[]
 for j,t in [(87,L),(88,K),(77,H),(76,B[9]^B[5]^B[11]^B[12]^B[20]^B[33])]:
  out+=guard(j,phase(P,t))
 # M from the CEGIS panel
 m=(xs(5,11,12,20)&xs(6,10,11,33,8,9))^xs(36,5,6,10,12,26,33,8,9)
 assert V==A[26]^(xs(11,26,24)&m)
 out+=controls([[5,11,12,20],[6,10,11,33,8,9]],target=14)+pulse(14,[36,5,6,10,12,26,33,8,9])
 out+=controls([[11,26,24],[14]],target=23)+pulse(23,[26])+['Z q23 if b89']
 out+=controls([[35,23],[25,11,23]],target=15)+pulse(15,[23])+['Z q15 if b90']
 out+=['HMR q14 b1987']+guard(1987,phase(P,m))
 z=P.pop(8)
 out+=['HMR q8 b2011']+guard(2011,phase(P,z))
 out+=pulse(31,[11,15])+p[19614:19620]+[p[19621]]
 out+=sub(p[19712:19800],{9:8})
 # q31 = D31. R, T, Y0, Y1 produced before further measurements.
 out+=controls([[5,12],[10,33]],target=7)+pulse(7,[5,10,33])+['Z q7 if b66']
 out+=controls([[5,12,20,33],[20,7]],target=8)+pulse(8,[20])
 out+=pulse(23,[7,12,20,26,35,25,33,36])+['Z q23 if b78']
 out+=pulse(31,[11])
 out+=controls([[5,10],[5,33]],target=14)+pulse(14,[10,20,26,33,35,7,8,31])+['Z q14 if b79','CX q14 q31']
 # Retire U, then original q25, q24, q9. Share one correction between the latter two.
 ids=[36,5,6,10,11,12,20,26,33,35,7,8,31,23,14]
 P=dict(zip(ids,ms+[Y0,Y1]));P.update({9:A[9],24:A[24],25:A[25]})
 for t,b,j in [(U,1613,15),(A[25],1985,25)]:
  P.pop(j,None)
  out+=[f'HMR q{j} b{b}']+guard(b,phase(P,t))
 P.pop(24)
 out+=['HMR q24 b1986']
 M0=xs(5,6)&xs(11,12)
 out+=guard(1986,controls([[5,6],[11,12]],target=24)+phase({**P,24:M0},A[24]))
 P.pop(9)
 out+=['HMR q9 b2010']
 abc=[[ids[i+1]for i in vec(k)]for k in (3,24,4065)]
 out+=guard(2010,guard(1986,phase({**P,24:M0},A[9]))+inverse(1986,phase(P,A[9],abc)))
 out+=guard(1986,['HMR q24 b2009','PUSH_CONDITION if b2009']+phase(P,M0)+['POP_CONDITION'])
 # Second high adder with translated work lines
 out+=p[19816:19823]+p[19834:19841]+[p[19859]]
 out+=pulse(31,[6])+controls([[35,14],[31]],target=30)+pulse(30,[14])+['Z q30 if b80','CX q30 q22']
 out+=sub(p[19943:20031],{7:25,14:24})
 out+=pulse(31,[6])
 P.pop(11)
 out+=['HMR q30 b1616']+guard(1616,phase(P,Y2))
 P.pop(14)
 out+=['HMR q14 b1999']+guard(1999,phase(P,Y1))
 P.pop(23)
 ids=list(P)
 abc=[[ids[i+1]for i in vec(k)]for k in (3,72,774)]
 out+=['HMR q23 b2008']+guard(2008,phase(P,Y0,abc))
 out+=p[20055:20062]+['CX q5 q6','X q12','CX q7 q20','SWAP q7 q25']+p[20075:20082]
 out+=['Z q8 if b67','X q2']+pulse(31,[35,5,8])
 return out
def prove(r):
 state=sym.State();state.apply(tape[:lo]);a=state.fork();b=state.fork()
 a.apply(tape[lo:hi],True);b.apply(r,True)
 for i in range(36):
  if a.q[i]!=b.q[i]:print('wire',i,[(k,v.bit_count())for k,v in sym.add(a.q[i],b.q[i]).items()])
 print('sign',[(k,v.bit_count())for k,v in sym.add(a.sign,b.sign).items()][:20])
 diff={k for k in a.bits.keys()|b.bits.keys() if a.bits.get(k)!=b.bits.get(k)}
 print('dead bits',sorted(diff))
 assert not set(' '.join(tape[hi:]).split())&diff
 assert a.q==b.q and a.sign==b.sign and a.stack==b.stack and a.rot==b.rot
 for z in (a,b):assert len(z.hmr)==len(set(z.hmr))
 print('PASS',N,len(r))
def write(r,name,combined=False):
 v=raw[:23]+tape[:lo]+r+tape[hi:]
 if combined:
  y=str(kickmix.Circuit.from_file('pair/pair.kmb')).splitlines()[23:]
  assert y[:21338]==tape[:21338] and y[21517:]==tape[21505:]
  v=v[:23+lo+len(r)+21338-hi]+y[21338:]
 kickmix.Circuit('\n'.join(v)+'\n').to_file(name,format='kmb')
 assert str(kickmix.Circuit.from_file(name)).splitlines()==v
 print(count(name))
if __name__=='__main__':
 r=make();prove(r);write(r,sys.argv[1]);write(r,sys.argv[2],True)
