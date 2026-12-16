# 逆平方根36Q D654–665：4行の上位更新をまとめるための「後で測定符号を返せる」部分空間

2026-12-17 JST。比較親 [D553 再生・公式両salt](https://github.com/corcondor/gvqcc/blob/b217c5a57d24f1f1bc5c47665d91b591e479ce0d/research/invsqrt-astra-notes/2026-12-17-e039347e-d529-d553-two-time-mixed-phase-ja.md)、SHA-256 e039347e769dfa4c62363bdcce1056e31cf54bc0c599e8f4a7d79dedf48c81cb。36Q、一般角33、期待6T、期待実行1,391.34375 paid、費用58,632.643456。**全体差0。限定した移送案は棄却。新しい子の公式実行・提出はなし。**

[旧D42](https://github.com/corcondor/gvqcc/blob/aee27af8f43fdb91a99d6c2042c55aa434b05fe0/research/invsqrt-astra-notes/2026-12-16-bd33a6d3-d42-d43-routing-rows-ja.md) の下位F,H,G保持、[D147](https://github.com/corcondor/gvqcc/blob/a281561719ff3287e27199f9229f68c2a6099c48/research/invsqrt-astra-notes/2026-12-16-f5c0dfdb-d146-d148-phase-fiber-obstruction-ja.md) の下位w,z,c配置とは別。今回は**4行の上位2ビットへの書込み**をまとめる。[ATG §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf) から「どの位置まで役割を運ぶか」を借りるが、幾何価格を実ゲート費に換算しない。[Soeken §II (3)–(4)](https://arxiv.org/pdf/2005.01778) はXORとANDの分離、[KickMix §II.1 (1), §III.1.3](https://arxiv.org/html/2610.23832v2#S2.SS1) と [Kornerup–Sadun–Soloveichik §2.3](https://arxiv.org/html/2110.08973v3#S2.SS3) は測定で生じる相対符号を分けて数える根拠。

## 1. 最後の2行では2積が1積に見える

LはKMX宣言23行込み1始まり、原則として命令の直前。＋はXOR。各行の入口で b=q3、a=q4、桁上げ Cᵢ は以下。1行につき (b,a) が (b+Cᵢ, a+bCᵢ) に変わる。後3行は q3 を先に更新するが (b+Cᵢ)Cᵢ+Cᵢ=bCᵢ。

|i|入口/Cᵢ|q4書込み|q3更新|行内確認断面|
|---:|---|---|---|---|
|0|L25221/q30|L25221 CCX q3 q30 q4|L25225|L25241|
|1|L25679/q14|L25686 CCX q14 q3 q4、L25688 CX q14 q4|L25679|L25711|
|2|L25972/q14|L25975 CCX q14 q3 q4、L25977 CX q14 q4|L25972|L25998|
|3|L26290/q14|L26311 CCX q14 q3 q4、L26313 CX q14 q4|L26290|L26338|

連続する C をV,Wとすれば、q4に加える値は
```
bV+(b+V)W = V+(b+V)(V+W).
```
従ってVをWの位置まで保持し、Vをq4に無料のCXで加えてから右の積を加えれば、ここだけはCCX 1個減。ところが第2行（i=2）のVは L25979 CX q30 q14 で形が変わり、L25998 HMR q14 b1544、L25999 CZ q33 q0 if b1544 で払う。次に L26288 CCX q10 q0 q14、L26289 CX q30 q14 でWを作る。q14にV+Wを残すだけでは、上の積を作る制御と出口 q3=b+V+W が同時には揃わない。q4を読む本命の非線形命令は L26645 CCX q4 q35 q23。その前のb474依存CZ群や L26630・26631 のb2124依存S/Tも、単に省けるわけではない。

## 2. 候補の生成より先に、返済できるラベルを選ぶ

以下は独立な生HMRが全て0の合法な1履歴、合法入力 x=1+floor(i·3133452/22000), 0≤i<22000。**反例用部分集合**。子の認定をするための全域検証ではない。親の下位積・q3の更新と最終的なq4以外のデータ日程は固定。旧q4は制御や追加ラベルに使わず、新たに持ち越す線は、上位を元に戻した後に独立にHMRし、既存データ経路上のZ/CZだけでその新コインの符号を返すモデル。HMRビットを新しく一つ反転して他を固定した時の相対符号差が保持値そのものになるので、この条件は必要。

- E：L25191から断面jまで定数とq4以外の全物理線が張る空間。時刻を無視した保存まで許す。可逆アフィン操作で方向は増えず、HMRで減り、活性なCCX/CSWAPの直後を追加する。
- R：j以後、回路末尾までの各時点で同時生存する物理線の次数≤2の全単項式の張る空間の**和**（定数込み）。q4も親の値で許す。符号補正に間に合わない時点も許す緩和。測定後の親経路を変えない場合だけに使う。
- J=E∩R。Eの各列をRの階段基底で正規剰余にし、その核からJを作る。何本保持しても、それぞれを独立の新コインで無料返済するなら残せる方向はJ内。実際に使える線の数や消去順はここでは緩めている。
- H=J+span(q4を除くjの生存線)、F=E+Q₂(H)。jでアフィン制御の直書き積、さらにそのような積の任意のXORまで許すが、追加積を次の積の因子にすることは許さない。過去の高位更新 Tᵢ=bᵢ Cᵢ の一部をjに集めるには、その和がFに属する必要がある。

|j|dim R|dim E|dim J=dim H|dim F → T全列追加|通る非空マスク|
|---:|---:|---:|---:|---:|---:|
|25221|10708|36|36|618→618|1|
|25679|10440|44|39|716→717|2|
|25972|10203|51|38|689→691|4|
|26290|9968|58|39|729→732|8|

第i行をビットiとすると、全26マスク（1+3+7+15）で**通ったのは毎回その断面自身の1項だけ**。最終断面で3本の過去の更新はFを法として独立。特に i=2,3 の2項をまとめるマスク12は通らない。入力部分集合への制限は全域の線形等式を保つため、この履歴を含む固定モデルの棄却には十分。これは階数でpaidの絶対下界を出したという意味ではない。既払いの別積まで変更する、同一コインに複数の義務を担わせる、後段のデータ日程を変える、別履歴に絞って親と切り替える場合には、E/R/Jから取り直す。

## 3. 再生

下のコードだけをUTF-8/LF、末尾空行込みで strict_d665.py とし、親を strict_d553.kmb と同じフォルダに置いて、OPENBLAS_NUM_THREADS=1 nice -n17 python -Bu strict_d665.py 。Python 3.12.16、numpy 2.3.5、kickmix 1.0.0。実行時は同じソースを標準入力で供給。PID 5（実行領域内）、wall 25.962秒、CPU 25.885秒。ソースSHA-256 d3daf4ca1ecfb5396f546c38cdfeb30a178f00b1c31b46024034db10d86f7770。途中保存不要の一発計算。完了。正例は親の各単独積。新規KMBなし、公式の再走なし。次は無料返済の前提自体を外し、既存の測定付き算術への引渡しを調べる。

```python
import numpy as np, kickmix as km, hashlib
from itertools import combinations
from operator import xor
from functools import reduce
from pathlib import Path
N=22000
f='strict_d553.kmb'
assert hashlib.sha256(Path(f).read_bytes()).hexdigest()=='e039347e769dfa4c62363bdcce1056e31cf54bc0c599e8f4a7d79dedf48c81cb'
d=['']+str(km.Circuit.from_file(f)).splitlines()
def replay(raw=0,end=None,xx=None,lines=d):
 M=(1<<N)-1
 xx=(1+np.arange(N,dtype="u8")*3133452//N).astype("u4")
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
print("START",os.getpid(),sys.version,np.__version__,importlib.metadata.version("kickmix"),time.asctime(time.gmtime()),"partial")
rankker=le
def unpack(v):return np.unpackbits(np.frombuffer(v.to_bytes((N+7)//8,'little'),'u1'),bitorder='little')[:N]
def pack(a):return int.from_bytes(np.packbits(a,bitorder='little').tobytes(),'little')

def reducebasis(cols):
 B,K=rankker(cols);return [a for a,b in B.values()]
def Q2(V):return [V[i]&V[j]for i in range(len(V))for j in range(i+1)]
def pop0(v):return (v&-v).bit_length()
def rr(V,t):
 B,K=rankker(V)
 return len(B),len(rankker(V+[t])[0])



R={};cnt=0
def add(v):
 global cnt
 if not v:return
 cnt+=1
 while v:
  j=v.bit_length()
  if j not in R:R[j]=v;return
  v^=R[j]
def ok(v):
 while v:
  j=v.bit_length()
  if j not in R:return False
  v^=R[j]
 return True

def mod(v):
 z=0
 while v:
  j=v.bit_length()
  if j not in R:
   a=1<<(j-1)
   z^=a;v^=a
  else:v^=R[j]
 return z
def inter(A):
 _,K=rankker([mod(x)for x in A])
 return reducebasis([expr(k,A)for k in K])
pcs=[25221,25241,25679,25711,25972,25998,26290,26338]
Q={j:q[:] for j,g,p,t,q,b in replay(0,26645)if j in pcs or j>=25191 and d[j-1].startswith(('CCX ','CSWAP '))}
Y=[Q[j][i]for j,i in zip(pcs[::2],[30,14,14,14])]

T=[Q[j][3]&v for j,v in zip(pcs[::2],Y)]
for i,v in enumerate(Y):
 assert T[i]==Q[pcs[2*i]][4]^Q[pcs[2*i+1]][4]
 assert v==Q[pcs[2*i]][3]^Q[pcs[2*i+1]][3]
def check(j):
 q=Q[j];n=pcs.index(j)//2+1
 E=reducebasis([mask]+[a for z,Z in Q.items()if 25191<=z<=j for k,a in enumerate(Z)if k!=4])
 J=inter(E)
 H=reducebasis(J+[a for k,a in enumerate(q)if k!=4])
 F=E+Q2(H)
 L,K=rankker(F)
 V=[a for a in T[:n]]
 passes=[m for m in range(1,1<<n)if solve(L,expr(m,V))!=None]
 r=len(L);rnew=len(rankker(F+V)[0])
 print('cut',j,'suffix',len(R),'E J H',len(E),len(J),len(H),'rank',r,rnew,'pass',passes,'time',time.monotonic()-start)
# Current j=26290, then all subsequent paid products add at most one line direction each
for j,o,p,g,q,bits in replay(0,len(d)-1):
 if j<26290 or not g:continue
 if j==26290:
  for x in Q2([mask]+q):add(x)
 if o in ('CCX','CSWAP'):
  W=q[:]
  z=W[p[0]]&(W[p[1]]^(W[p[2]] if o=='CSWAP'else 0))
  Tgt=p[-(2 if o=='CSWAP'else 1):]
  for i in Tgt:W[i]^=z
  for i in Tgt:
   for a in W:add(a&W[i])
check(26290)
prev=26290
for cur in [25972,25679,25221]:
 # add all coexisting quadratic columns at the earlier interval
 for j,o,p,g,q,bits in replay(0,prev):
  if j<cur or not g:continue
  if j==cur or o in ('CCX','CSWAP','HMR'):
   for x in Q2([mask]+q):add(x)
 check(cur)
 prev=cur
print('end',time.monotonic()-start,time.process_time()-start_cpu)

```
