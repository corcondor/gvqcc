# 36Q 逆平方根 D584–592：隣接する二つの加算を束ねた4積解と、上端の異なる桁が残した272反例

2026-12-17 JST。固定親は [D553](https://github.com/corcondor/gvqcc/blob/b217c5a57d24f1f1bc5c47665d91b591e479ce0d/research/invsqrt-astra-notes/2026-12-17-e039347e-d529-d553-two-time-mixed-phase-ja.md)、SHA-256 e039347e769dfa4c62363bdcce1056e31cf54bc0c599e8f4a7d79dedf48c81cb、36Q、33一般角、期待6 T、1,391.34375 paid、58,632.643456。**4積への代数的な置換はできたが、元の後段へつなぐとデータが違うので採用しない。全体の純減0。** 後段で破れたため新KMBの公式再走・提出なし。以下PCはKMXの宣言23行込み1始まり、値は命令実行直前。

[旧4行の先頭積ペア](https://github.com/corcondor/gvqcc/blob/e929bbb1664f89293f1825b71d32bf68ef87ef08/research/invsqrt-astra-notes/2026-12-17-718d502a-d431-d443-paired-carry-projection-ja.md) と [旧q25位相の二積分解](https://github.com/corcondor/gvqcc/blob/e51207c2ef117d3d8fae51f2c2535924c0098749/research/invsqrt-astra-notes/2026-12-17-718d502a-d451-d527-paired-direction-ja.md) とは異なり、二つの加算の最初の桁上げを入れ替えてよいかを実命令で試した。計算モデルは [Soeken §II (3)–(4)](https://arxiv.org/pdf/2005.01778) のXOR・AND、測定の取り扱いは [KickMix §II.1 (1), §III.1.3](https://arxiv.org/html/2610.23832v2#S2.SS1)。[ATG §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf) の着想は「辺を過ぎて個別の値を持つ必要があるか」の判断にだけ使い、幾何価格をpaidと等置しない。以下の限定的な計算結果はLean証明でも全回路下界でもない。

## 1. 5積をいつどこに書くか

L33358の (a,b,c,d,e,t,r)=(q5,q10,q12,q20,q33,q26,q35)。以下の＋はXOR。6変数 a,b,c,d,e,t は全64語、コードでは13線512語を全3,133,452入力から抽出し、各ラベルが同一語内で一致することも確認する。

- L34196 CCX q5 q10 q7：P=(a+b)(a+c)。
- L34252 CCX q5 q20 q14：Q=(1+a+b+c+d)(a+b+c+e)。
- L34319 CCX q10 q5 q8 と直後のアフィン演算：T=(1+b+d)(a+b+Q)+a。
- L34388後の q31 が J=P+Q+T+d+t+e+r。J₀=J+t+r は6変数の関数。
- h=b1985=1なら L34447 CCX q25 q15 q9 と L34501で E=(t+T)(a+r+J+T)+T=t+(a+J₀)(t+T)。L34973で q30 と交換し、L36050から消費。
- m=b2008=1なら L35906 CCX q8 q10 q25 と後段のXORで G=(b+c)(b+d)(b+e)+d。L37005で q30 と交換。m=0なら L37014 CCX q25 q20 q30 側で生成。両方とも L37087から消費。

**K=a+J₀=0の半分ではTの個別値はEに不要。** ただしTはHMRの補正にも現れる。ここではまずデータだけの必要条件を調べた。

## 2. 出力の拘束を変える

固定6入力、自由アフィン操作、2入力積4本。先頭の2つの線形因子は定数と基底交換を除くと (63×62)/6=651平面。入力と先頭積を合わせた空間に、J₀,E,G の3方向が独立に追加される。実際、Eの4次成分が非零でJ₀,Gの3次成分は互いに独立。したがって残り3本の各段は3出力の線形結合を1本ずつ与える必要がある。1積で作れるかは、今の座標を W とし、一方の線形形式 u を列挙して目標が W+uW にあるかを解く。個別出力を守るモデルに4積解は0。

次に J₀ と **整数和** E+G を守る。M=E XOR G を固定し、M=0の40語でだけ E′=E とすれば G′=M XOR E′ でよい。M=1の残り24語では二者を交換できる。E′が自由なのは量子データ上の表現だけで、入力に応じて回路を無料で分岐できるという意味ではない。M=0上でEを二次空間とJ₀に追加したときの階数は23→24なので、先頭積はここでも出力と独立。Mは4次なので第2積はJ₀またはE′またはE′+J₀を、先頭積とアフィン式を法として出す。後2者は制限集合上で同じ線形方程式を解き、全域で残る積の違いを保存して残りを合成した。

得たのはこの列挙で**10件**。同じ出力の順序や異なる内部積を含み、10個の異なる回路全体ではない。E′とG′の交換も含め、δ=E′ XOR E=G′ XOR G の真理値表は4種類。6入力をビット0から a,b,c,d,e,t の順に並べたインデックスで表す。

## 3. 実サフィックスが破る条件

h=1、m=0/1、他の生測定結果を0に固定した合法履歴。最も候補に有利なように、それ以前のデータをすべて親どおりとしてL36050直前とL37087直前の q30 だけを同じδで変える。前者は q30→q22、q30→q35、CCX q35 q22 q9。後者は q30→q22、q30→q26、CCX q26 q22 q25。両者の加算は同じ桁から始まるが、第1はL36604 CCX q7 q11 q6、第2はL37592 CCX q7 q6 q5 まで達し、上端が異なる。L37930直前の全36線の差は下表。両mで一致。

|δ（16進）|変更入力|出口不一致|最初の x|差のある線|
|---|---:|---:|---:|---|
|0080010000800100|195,847|272|4,097|q5|
|0081810000818100|391,644|545|4,006|q5|
|30280093c900140c|782,898|294,248|14|9線|
|30298093c901940c|978,695|294,521|14|9線|

前2つの差は全入力で **δ (q5+q6) ΔC₁**。q5,q6はL33358、ΔC₁はL36050のq30を反転したときL37087直前のq6が変わるか。二つの積の変更が消えるかは、単に E+G だけでなく、第1段が最上位の桁を捨てるかにも依存する。全入力でビットスライス差分を伝播し、CCX の差分には aΔb+bΔa+ΔaΔb を使用。HMRのデータは0にするが、位相は合格とみなしていない。合法履歴一つで出口不一致なら、このままは棄却できる。

L36604とL37592の双方にある生存値の二次空間の和に、旧親の補助値 (b+d)(b+e),J,T,P,q14@34612,Z,E′,G′ まで余分に許した。Zは旧q25とq23@33402の和。m=1の最良δの15,129入力部分集合で、q5の差を追加した階数は1,133→1,134、次のδは15,943入力で1,132→1,133。両時点の元の積に出力だけを足す補正では足りない。途中の上位キャリーの生成を変える案、別の読出し、測定基底や追加非線形値の変更までは除外しない。次に使う条件は、δをMで決めず **実際の加算で残る差を各入力で見て**、その差が見えない語にだけ置くこと。

## 4. 再現

下のコードを LF、UTF-8、末尾改行ありで strict_d592.py として保存。同じディレクトリに指定SHAの親 strict_d553.kmb を置き、Python 3.12.16、NumPy 2.3.5、KickMix 1.0.0 で `OPENBLAS_NUM_THREADS=1 nice -n17 python -Bu strict_d592.py`。コード本体SHA-256 7eb116e039dc4d9a6087586ef47d1e4928e35ffcf3f7ed68c07f024d25ddb4d0、実行記録のSHA-256 2c95e284cd46e726b0506266bbc72674a12d06f81fcc6bfb84598dca8c8b44eb。乱数なし。PID 6（実行環境内）、計時部 wall 4.744秒 CPU 4.708秒、完了。再開用の途中状態なし。KMBや非公開ログは添付しない。

```python
import numpy as np, kickmix as km, hashlib
from itertools import combinations
from operator import xor
from functools import reduce
from pathlib import Path
N=3133452
f='strict_d553.kmb'
assert hashlib.sha256(Path(f).read_bytes()).hexdigest()=='e039347e769dfa4c62363bdcce1056e31cf54bc0c599e8f4a7d79dedf48c81cb'
d=['']+str(km.Circuit.from_file(f)).splitlines()
def replay(raw=0,end=None,xx=None,lines=d):
 M=(1<<N)-1
 xx=np.arange(1,N+1,dtype="u4")
 q=[int.from_bytes(np.packbits(((xx>>i)&1).astype('u1'),bitorder='little').tobytes(),'little')for i in range(22)]+[0]*14
 b=[0]*6112;h=1;st=[]
 for j,l in enumerate(lines[1:(end+1 if end is not None else None)],1):
  w=l.split();g=w[0]
  if g in ('APPEND_TO_REGISTER','REGISTER'): continue
  f=h
  if 'if'in w:f &= b[int(w[-1][1:])];w=w[:-2]
  if g=='PUSH_CONDITION':st.append(h);h=f;continue
  if g=='POP_CONDITION':h=st.pop();continue
  p=[int(i[1:])for i in w[1:] if i[0] in ('q','b')]
  yield j,g,p,f,q,b
  if not f:continue
  if g=='BIT_INVERT':b[p[0]]^=1
  elif g=='HMR':q[p[0]]=0;b[p[1]]=raw>>p[1]&1
  elif g=='X':q[p[0]]^=M
  elif g=='CX':q[p[1]]^=q[p[0]]
  elif g=='CCX':q[p[2]]^=q[p[0]]&q[p[1]]
  elif g=='SWAP':a,c=p;q[a],q[c]=q[c],q[a]
  elif g=='CSWAP':a,c,d=p;v=q[a]&(q[c]^q[d]);q[c]^=v;q[d]^=v
  elif g not in ('Z','NEG','CZ','CCZ','Z_POW'):raise ValueError(l)


def word(q,indices):
 a=np.zeros(N,dtype="u4")
 for i,k in enumerate(indices):
  v=np.unpackbits(np.frombuffer(q[k].to_bytes((N+7)//8,'little'),'u1'),bitorder='little')[:N].astype('u4')
  a|=v<<i
 return a
def expr(i,V):return reduce(xor,(v for j,v in enumerate(V)if i>>j&1),0)
mask=(1<<N)-1
import time
start=time.monotonic()
def le(a):
 R={};K=[]
 for i,t in enumerate(a):
  m=1<<i
  while t:
   j=t.bit_length()
   if j in R:r,s=R[j];t^=r;m^=s
   else:R[j]=(t,m);break
  if not t:K.append(m)
 return R,K
def solve(R,t):
 m=0
 while t:
  j=t.bit_length()
  if j not in R:return
  a,b=R[j];t^=a;m^=b
 return m
def loc(z):
 while z:b=z&-z; yield b.bit_length()-1;z^=b
from operator import and_

import os,sys,importlib.metadata
from collections import Counter
start_cpu=time.process_time()
print("START",os.getpid(),sys.version,np.__version__,importlib.metadata.version("kickmix"),time.asctime(time.gmtime()),hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
rankker=le
def unpack(v):return np.unpackbits(np.frombuffer(v.to_bytes((N+7)//8,'little'),'u1'),bitorder='little')[:N]
def pack(a):return int.from_bytes(np.packbits(a,bitorder='little').tobytes(),'little')
L=[5,6,8,9,10,11,12,20,24,25,26,33,35]
Gs=[33358,33366,33386,33395,33402,33418,33468,33528,33565,33602,33613,33724,33734,33755,34448,34612,34646,34848,34903,35340,35461]
Q={j:q[:] for j,g,p,f,q,b in replay(1<<1985,35461,lines=d) if j in Gs}
q=Q[33358];x=word(q,L);u,ix,inv=np.unique(x,return_index=True,return_inverse=True)
def cp(z):
 a=unpack(z)[ix]
 assert np.array_equal(a[inv],unpack(z))
 return pack(a)
V=[cp(mask)]+[cp(q[t])for t in L]
A=cp(Q[33386][14]);B=cp(Q[33402][23]);W=cp(Q[33402][15]);Z=cp(q[25])^B
q5,q6,q8,q9,q10,q11,q12,q20,q24,q25,q26,q33,q35=V[1:]
f=V[0]
assert A==((q5^q11^q12^q20)&(q6^q8^q9^q10^q11^q33))^f^q5^q6^q10^q12^q26^q33^q8^q9
assert B==((q11^q24^q26)&A)^q26
assert W==((B^q35)&(B^q11^q25))^B
D=q11^q25^q35
assert W^((q11^q25)&q35)==(B&D)
def poly(V,k):
 J=[w for i in range(k+1)for w in combinations(range(1,len(V)),i)]
 vals=[reduce(and_,(V[t]for t in w),V[0])for w in J]
 return J,vals
def qr(V):return poly(V,2)[1]
def chk(U,t):return solve(rankker(U)[0],t)
def info(U,t):return len(rankker(U)[0]),len(rankker(U+[t])[0])

E,T,J,P,Ar=[cp(Q[34612][i]) for i in [9,8,31,7,14]]
hb=(q10^q20)&(q10^q33)
G=((q10^q12)&hb)^q20
def res(D,t):
 x=0
 while t:
  b=t.bit_length()
  if b in D:t^=D[b][0]
  else:r=1<<(b-1);x^=r;t^=r
 return x
def pairs(U):
 for x in U:
  for y in U:
   if x<y<(x^y):yield x,y

def basis(V):return [p for p,q in rankker(V)[0].values()]

Co=[f,q5,q6,q10,q12,q20,q26,q33,q35]
QQ=(f^q5^q10^q12^q20)&(q5^q10^q12^q33)
assert P==(q5^q10)&(q5^q12) and T==((f^q10^q20)&(q5^q10^QQ)^q5)
assert J==(P^QQ^T^q20^q26^q33^q35) and E==((q26^T)&(q5^q35^J^T)^T)
def linprod(U,t):
 if chk(U,t)!=None:return 0,0,chk(U,t)
 if not chk(qr(U),t):return None
 R0=rankker(U)[0]
 for i in range(2,1<<len(U),2):
  a=expr(i,U)
  r=chk(U+[a&t for t in U[1:]],t)
  if r!=None:return i,(r>>len(U))<<1,r&((1<<len(U))-1)
 return None
def planep(V):
 # V includes f
 R=rankker(V)[0]
 out={}
 for x0,y0 in pairs(set(range(2,1<<len(V),2))):
  t=expr(x0,V)&expr(y0,V); w=res(R,t)
  if w and w not in out:out[w]=(x0,y0)
 return out
I5=[f,q5,q10,q12,q20,q33]
B5=I5+[hb]
J0=J^q26^q35
def search():
 V=I5+[q26]
 ZB=[J0,G,E];tgt={i:expr(i,ZB)for i in range(1,8)}
 Q0=planep(V)
 print('N first',len(Q0),'rank',len(basis(V+list(tgt.values()))),'support',len(set(sum(((v>>i)&1)<<j for j,v in enumerate(V[1:]))for i in range(512))))
 C=Counter();wins=[]
 for t,(a,b) in Q0.items():
  W0=V+[t]
  for i in (1,2,3):
   cx=linprod(W0,tgt[i])
   if cx==None:continue
   W1=W0+[tgt[i]];C[(i,1)]+=1
   for j in range(1,8):
    if j>=i^j:continue
    cy=linprod(W1,tgt[j])
    if cy==None:continue
    W2=W1+[tgt[j]];C[(i,j,2)]+=1
    k=next(k for k in range(1,8)if k not in (i,j,i^j))
    cz=linprod(W2,tgt[k])
    if cz==None:continue
    wins.append(((a,b),i,cx,j,cy,k,cz))
 print('count',C,'wins',len(wins),wins[:4])
search()
V=I5+[q26]
M=E^G
care=f^M
Xk=[i for i in range(1,8)]
TGS=[J0,M,E]
VP=planep(V)

def canmask(W,t,C):
 return chk([w&C for w in qr(W)],t&C)!=None
def maskprod(W,t,C):
 if not canmask(W,t,C):return {}
 H=rankker(W)[0]
 R=rankker([w&C for w in W])[0]
 out={}
 for i in range(2,1<<len(W),2):
  a=expr(i,W);r=[a&v for v in W]
  D,ker=rankker([res(R,y&C)for y in r])
  j=solve(D,res(R,t&C))
  if j==None:continue
  rb={0:0}
  for g in ker:
   u0=res(H,expr(g,r))
   if u0 not in rb: rb.update({x^u0:val^g for x,val in list(rb.items())})
  for j0 in rb.values():
   b=j0^j
   y=expr(b,r)
   yy=res(H,y)
   if yy in out:continue
   lag=solve(R,(t^yy)&C)
   assert lag!=None
   out[yy]=(i,b,lag)
 return out
def tworem(W,vec):
 x,y=vec
 for i,(u0,v0)in enumerate(((x,y),(y,x),(x^y,x))):
  c=linprod(W,u0)
  if c==None:continue
  d=linprod(W+[u0],v0)
  if d!=None:yield i,c,d

C=Counter();wins=[];SV=[]
for t,(a,b) in VP.items():
 W=V+[t];j0=linprod(W,J0)
 if j0!=None:
  C['J']+=1; Wj=W+[J0]
  d0=linprod(Wj,M)
  if d0!=None:
   C['JM']+=1
   cand=maskprod(Wj+[M],E,care)
   if cand:raise AssertionError
  for y0,yi in maskprod(Wj,E,care).items():
   C['JH']+=1;d0=linprod(Wj+[y0],M)
   if d0!=None:wins.append(((a,b),'JH',j0,yi,d0));SV.append((t,y0^expr(yi[2],Wj),y0))
 for k in [0,1]:
  for y0,yi in maskprod(W,E^(J0 if k else 0),care).items():
   C['H'+str(k)]+=1
   for label,col1,col2 in tworem(W+[y0],[J0,M]):
    wins.append(((a,b),'H'+str(k),yi,label,col1,col2));SV.append((t,y0^expr(yi[2],W)^(J0 if k else 0),y0))
print(C,'wins',len(wins),wins[:4])

def ind(v):
 a0={}
 for i in range(512):
  lab=sum(((x>>i)&1)<<j for j,x in enumerate(V[1:]))
  a0.setdefault(lab,(v>>i)&1);assert a0[lab]==(v>>i)&1
 return sum(v<<k for k,v in a0.items())

def ex(z):
 return pack(np.unpackbits(np.frombuffer(z.to_bytes(64,'little'),dtype='u1'),bitorder='little')[inv])
DELTAS={ind(e2^e):ex(e2^e) for t,e2,y0 in SV for e in [E,G]}

def get_delta(m):
 Vd=[0]*36;map0={}
 for j,op,p,a,q,b in replay((1<<1985)|(m<<2008),37930,lines=d):
  if j<36050 or not a:continue
  if j==36050 or j==37087:
   assert cp(q[30])==(E if j==36050 else G)
   Vd[30]^=mask
  if j in (36050,36604,36789,36821,37087,37592,37861,37930):map0[j]=(q[:],Vd[:])
  if op=='HMR':Vd[p[0]]=0
  elif op=='CX': Vd[p[1]]^=Vd[p[0]]
  elif op=='SWAP': i,k=p;Vd[i],Vd[k]=Vd[k],Vd[i]
  elif op=='CCX':
   i,k,h=p;Vd[h]^=((Vd[i]&q[k])^(Vd[k]&q[i])^(Vd[i]&Vd[k]))
 return map0

for m in (0,1):
 m0=get_delta(m)
 D0=m0[37930][1]
 for k,z0 in sorted(DELTAS.items()):
  bad=reduce(int.__or__,D0)&z0
  print('delta',m,hex(k),'pop',z0.bit_count(),'bad',bad.bit_count(),'first',(bad&-bad).bit_length(),'lines',[i for i,d0 in enumerate(D0)if d0&z0])
  if bad.bit_count()<1000:
   assert bad==D0[5]&z0==z0&ex(q5^q6)&m0[37087][1][6]
 M0=m0
MF=M0[37930][1]

best=min(DELTAS,key=lambda k:(DELTAS[k]&reduce(int.__or__,MF)).bit_count())
print('best',hex(best))
def vmix(z,j):return [x^(z&v)for x,v in zip(*M0[j])]
def rd(v,xx):return pack(unpack(v)[xx])
def q2check(A,D,xx):
 YY=[(1<<len(xx))-1]+[rd(v,xx)for v in A]
 D0=rd(D,xx)
 V0=qr(YY)
 y=chk(V0,D0)
 return info(V0,D0),None if y==None else list(loc(y))[:10]

for k in (best,0x81810000818100):
 z=DELTAS[k];diff=MF[5]&z;C1=M0[37087][1][6]
 assert diff==z&ex(q5^q6)&C1
 assert not reduce(int.__or__,MF[:5]+MF[6:])&z
 bad=np.flatnonzero(unpack(diff))
 xx=np.unique(np.r_[np.arange(6144),bad,(bad^1)%N,(bad^128)%N,np.arange(8192)*N//8192])
 print(hex(k),len(bad),len(xx))
 ext=[ex(y)for y in [hb,J,T,P,Ar,Z]]+[z^ex(E),z^ex(G)]
 for pc in (36604,37087,37592,37861):
  U1=vmix(z,pc)+ext
  print('q2',pc,q2check(U1,diff,xx))
 V1,V2=[vmix(z,t)+ext for t in (36604,37592)]
 w1=[(1<<len(xx))-1]+[rd(v,xx)for v in V1]
 w2=[(1<<len(xx))-1]+[rd(v,xx)for v in V2]
 print('qsum',info(qr(w1)+qr(w2),rd(diff,xx)))

print("END",time.monotonic()-start,time.process_time()-start_cpu)
```
