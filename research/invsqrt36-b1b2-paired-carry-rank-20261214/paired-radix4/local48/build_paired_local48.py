"""Research-only localization of 48 HMR debts. Original circuit Syed Asad Ali, Apache-2.0; retain upstream NOTICE/LICENSE."""
import hashlib,struct,sys
from pathlib import Path
D=Path(__file__).resolve().parent
PARENT='40dc0aa0e1258251e112697fb117f69c072cf680738ee09c811d803d2fc5dd39'
CANDIDATE='5340c996f89753bb0207cedb730416713b8e6385180d5a3e5dca693fb60b6ead'
H=struct.Struct('<4I9Q');S=struct.Struct('<QQ');COL={0:(),1:(7,),2:(5,6),3:(2,3,4)}
def parse(raw):
 h=H.unpack_from(raw,16);p=16+H.size;sec=[]
 while p<len(raw):
  k,n=S.unpack_from(raw,p);p+=S.size;sec.append((k,raw[p:p+n]));p+=n
 c=dict(sec);it={k:iter(memoryview(c[k]).cast('I')) for k in range(2,10)}
 ops=[(v,tuple(next(it[k]) for k in COL[(v>>4)&3]),next(it[8]) if v&64 else None,next(it[9]) if v&128 else None) for v in c[1]]
 assert len(ops)==h[4] and all(next(x,None) is None for x in it.values())
 return raw[:16],h,sec,ops
def serialize(k,ops):
 pre,h,sec,_=k;c={k:bytearray() for k in range(1,10)}
 for v,w,m,b in ops:
  c[1].append(v)
  for k,j in zip(COL[(v>>4)&3],w):c[k]+=struct.pack('<I',j)
  if v&64:c[8]+=struct.pack('<I',m)
  if v&128:c[9]+=struct.pack('<I',b)
 h=list(h);h[4:10]=[len(ops)]+[len(c[k])//4 for k in (2,5,7,8,9)]
 return pre+H.pack(*h)+b''.join(S.pack(k,len(c.get(k,v)))+bytes(c.get(k,v)) for k,v in sec)
def g(v,w=(),m=None,c=None):return v,tuple(w),m,c
def CX(a,b):return g(33,[a,b])
def CCX(a,b,t):return g(49,[a,b,t])
def HMR(a,m):return g(80,[a],m)
def Z(a,m):return g(144,[a],None,m)
def CZ(a,b,m):return g(160,[a,b],None,m)
def local(c,a,h,t,m):
 return [HMR(t,m),Z(c,m),Z(a,m),CZ(a,h,m),CZ(c,h,m),CZ(c,a,m),g(64,(),m)]
CLEAN=[7,9,21,23,24,27]
SPLITS=[4,4,3,5,4,4,4,4]
def row(ops,lo,j):
 A=[];H=[];c0=ops[lo+11][1][0]
 for z in [11,17,24,31,38,45,52]:
  c,a=ops[lo+z][1];c2,h=ops[lo+z+1][1]
  assert c==c2 and ops[lo+z+2][0]==49 and ops[lo+z+2][1][:2]==(a,h)
  A.append(a);H.append(h)
 assert not (set(CLEAN)&set(A+H+[c0]))
 labels=[152+7*j+i for i in range(7)];split=SPLITS[j]
 q=ops[lo:lo+11];live=[c0];old={};available=CLEAN[:]
 def produce(i):
  c=live[-1];t=available.pop(0);a,h=A[i],H[i];live.append(t);old[i]=(c,a,h,t)
  q.extend([CX(c,a),CX(c,h),CCX(a,h,t),CX(c,a),CX(c,t),CX(a,h)])
 for i in range(split):produce(i)
 boundary=live[-1]
 for i in reversed(range(split-1)):
  c,a,h,t=old[i];q+=local(c,a,h,t,labels[i]);available.append(t)
 for i in range(split,7):produce(i)
 c=live[-1];oldc=ops[lo+59][1][0];assert oldc in CLEAN
 for z in range(59,64):
  v,w,m,b=ops[lo+z];q.append(g(v,[c if t==oldc else t for t in w],m,b))
 assert ops[lo+64][0]==80
 for i in reversed(range(split,7)):
  c,a,h,t=old[i];q+=local(c,a,h,t,labels[i]);available.append(t)
 q.append(HMR(boundary,labels[split-1]));q+=ops[lo+65:lo+74]
 assert len(q)==110 and sum(v&127==49 for v,*_ in q)==8
 return q
def main():
 parent=Path(sys.argv[1]) if len(sys.argv)>1 else D/'../../joint-coordinate/invsqrt36_1419_3750.kmb'
 output=Path(sys.argv[2]) if len(sys.argv)>2 else D/'paired_local48.rebuilt.kmb'
 raw=parent.read_bytes();assert hashlib.sha256(raw).hexdigest()==PARENT
 k=parse(raw);ops=k[-1];assert serialize(k,ops)==raw
 out=ops[:]
 for j in reversed(range(8)):
  lo=2865+74*j;out[lo:lo+74]=row(ops,lo,j)
 data=serialize(k,out);assert hashlib.sha256(data).hexdigest()==CANDIDATE
 output.write_bytes(data);print(CANDIDATE,len(out))
if __name__=='__main__':main()
