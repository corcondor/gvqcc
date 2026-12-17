# D938–953　最初に消す線を変えた例：一つの符号は2積で表せるが、残る二つを払うと期待値が逆転する

2026-12-17 JST。比較親 [D851](https://github.com/corcondor/gvqcc/commit/41ccc2a67b485db28e8cc09b3f3bf72f448433c3) SHA-256 `22b8439f7f9051f9098863e544591e3437f1f27f87ef5dac3960a84f4af0ee68`、36Q、33一般角、平均6T、期待1,390.84375 paid、費用58,614.643456。**この候補は棄却、全回路改善0。** 新しいKMB・公式再実行・提出はない。PCは親を生成した [D553](https://github.com/corcondor/gvqcc/commit/b217c5a57d24f1f1bc5c47665d91b591e479ce0d) の宣言込みKMXで1始まり、命令直前。D851で既に軽くした後続加算の差は数え直さない。

[Soeken §II (3)–(4)](https://arxiv.org/pdf/2005.01778)の積＋アフィン形式、[KickMix §II.1 (1)](https://arxiv.org/html/2610.23832v2#S2.SS1)の測定符号、[Kornerupほか §2.3](https://arxiv.org/html/2110.08973v3#S2.SS3)の一時変数の後始末を基にした。時刻と保持座標を分ける着眼は[ATG §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6108-L6145)。以下の具体的なブール商空間の判定は本実験で導出したもので、これらの原著からの引用定理ではない。

[前報 D891–925](https://github.com/corcondor/gvqcc/commit/693d063efbd0a927faea47d4efd2ccc6321274b5)では O と補助情報を同時生成し、最後に消す q9 に対する補正を調べた。今回は**最初の測定を変更**し、残す2方向を変える。[Ueda §IV-B/C (5)–(10)](https://arxiv.org/html/2612.00850v1#S4.SS2)の境界をまたぐ保持数と前後の作業領域を区別する設計を参考にした。本件では保持数だけでなく、渡すブール関数そのものと各測定後の位相を状態に含める。論文の固定XAGをこちらのHMR付き計算・paidにそのまま当てはめていない。

## 1. 境界と測定の契約

D553 の L21773 CCX q18 q1 q15、L21780–21781 の SWAP を経た後を考える。元は L21830 HMR q30 b1178、L21863 HMR q15 b1179、L21945 HMR q9 b1180 の順。g=q9@21945、L₁=q15@21829、L₂=q30@21829、F=q7@21946。後述の式で g,L₁,L₂ は論理名であり、逆向きにPCを読んで未来の値を制御に使うわけではない。**元のアフィン配線変更を無償とした緩和**で g を先に測り、残る2線を

    y = L₁ + λ₁ g,    z = L₂ + λ₂ g      (+ は XOR)

またはその可逆線形結合にする。係数 λ = λ₁ + 2λ₂（ここだけ整数）。最初の測定結果を m とし、残りは独立・均等の測定結果。符号をこの3コインで処理し、元の測定結果を別の時刻へ割当てるのに必要な手間や回路幅は下界側では免除した。以下は「1個目の結果で g の符号が生じる」「m=0 のとき残り2方向を消すまでは符号を前払いしない、残る線の基底はアフィン変更のみ」「既払の別の非線形値を持ち越さない」という逐次モデル。m=0 のとき有料の前払いをして次の消去を安くする場合はこの下界を流用しない。

V は q1,q16,q18,q21,q27,q34,q14,q5,q35,q23 @21988 と F の11方向。このうち q18 は一時的な XOR を含む。Q_k は到達集合に制限した k 次以下のブール多項式の張る空間（定数含む）。L22331 の15本、D851の b534=b2713=0 に対応する2種類の後段積とJに対する二次式の和、W と各入力・Jとの積、a·h·W をまとめて H とした。H は階数202。両結果で本来同時に使えない列も入れた緩和だが、対象外の別時刻・別の枝・別の追加算術の列まで網羅していない。H の列定義は下記コードの ct そのもの。量子ビットを古典分岐とみなさない。

D553 の実体から、測定履歴は b1180=1 以外0で**データ座標を採取**し、x=1…3,133,452 のすべてを 9,435 ラベルへ圧縮。使用する各値で圧縮前後の一致を assert する。変更案の m はこの固定座標における符号の変数として扱う。全履歴の回路検証を行ったという意味ではない。

## 2. g だけを見ると短くできる

λ=0,1,2,3 に対し rank(H + Q₃(V,y,z)) は順に 408,407,409,404。g を加えると全て +1。1 paid のみでは少なくともここで3次を超えられない。逆に λ=1 なら ℓᵢ を (V,y,z) の低位ビットからの線形マスクとし、

    P = ℓ₄₁₃ ℓ₂₅₈₆,    Q = ℓ₁₁₄₅ ℓ₆₁₇₀
    g = PQ + P ℓ₄₆₀₈ + Q ℓ₄₅₉     mod H + Q₂(V,y,z)

が成立。λ=2 では P=ℓ₁₀₄ℓ₆₁₉₆、Q=ℓ₉₂₅ℓ₂₄₆₄、g=PQ+Pℓ₁₅₆₇ が同様に成立する。プログラム末尾で9通りの面に対し、各々16通りの分解を再確認した。これは正例の検算で、9が全解数という主張ではない。2積の同時格納とHの因果的な実装は別問題である。

## 3. 次に消す線の障害

m=0 で未清算の方向を考える。片方を測定した後に残す χ は、(g,L₁,L₂) のマスク 2…7 のいずれか。各 χ ごとに χ と独立な3個の剰余類の代表 R=min(j,j XOR χ) を扱う。最後の測定だけが1となった場合用に χ なしの7方向も扱う。コインにより R が R+χ に変わっても、最初に χ を持っている緩和では同じ剰余となる。全て R は H+Q₃(V,χ) の外。

**二つの有料ゲートで届くための必要条件。** 二つの CCZ だけなら3次まで。最初に積 P=XY を生成し、CCZ の因子に P が混ざるなら、因子を線形変換し二次部分を除くと P を含む因子は1つまで。CCXを2回の場合、2番目の積 Q は ZW または (P+U)Z、最後の二次位相の Q を含む部分は Q(P+U′) の形にできる（4次が必要な場合）。後者では P²=P により P·Z(U+U′) が4次、PZ と UU′Z が残る。よって両者とも独立な4線形因子 X,Y,Z,W を使い、P=XY, Q=ZW として

    R + PQ ∈ H + Q₂ + P·Q₁ + Q·Q₁

が必要。上記は積＋アフィンのモデルで、CSWAP は一つの二入力積とアフィン更新に展開できる。条件付き分岐を固定した後も符号を別にする任意角や T の追加等は対象外。

4次の剰余でまず独立な4方向の面を探す。面にある全ての非零 α で R∈H+Q₃+αQ₃、最初の2方向 i,j で R∈H+Q₃+ijQ₂ が必要。列挙順は最高ビットをピボットに取る既約基底、保持値 χ は最大1方向なので最初の3方向は元の11次元側に選べる。4方向目は i,j,k との積を線形方程式で解き、核も列挙。χ なしで0面、χ=2…7 で順に 0,0,0,1,0,4 面。残る5面それぞれの二次因子対を、4次元内で直和になる2平面の順序なし280組ずつ全て試すと、上式を満たすものは **0**。例：χ=5、R のマスク3、4方向 (104,391,1592,2614) は四次では通るが、三次以下を含めると通らない。

したがって m=1 なら残るコインの値にかかわらず最低2（追加の y,z は Q₁ に入る）。m=0 なら残る2コインが両方0のとき以外は最低3。後者では両方1なら、片方が残る時点から全ての補正を使える緩和でも必要、という計算である。対象の等確率分岐で

    (2 + 3 × 3/4) / 2 = 17/8 = 2.125 > 4 × 1/2 = 2.

ゆえに、この固定の後段・保持・符号契約で、この枝に限った早期消去は不採用。**全回路で2が最小とは言わない。** 次は測定の基底を替えるだけでなく、F=A+K として合流させていた2積を境界で別々の物理線へ書き、消す前に利用可能な値の集合を変える。Lean 型検査は行っていない。

## 4. 再現

公開済みのノートに記した D553 SHA-256 `e039347e769dfa4c62363bdcce1056e31cf54bc0c599e8f4a7d79dedf48c81cb` と同一の実体を strict_d553.kmb として別途用意すること。ここにはバイナリを含めない。Python 3.12.16、NumPy 2.3.5、KickMix 1.0.0、g++ 14.2.0。固定入力なので seed なし。今回のCPU時間例は前処理1.67秒、面の探索1.07秒、正例と最終検算6.40秒（最後は前処理を含む）。2本とも末尾の空行を含む。

```sh
export OPENBLAS_NUM_THREADS=1
sha256sum recheck953.py strict_d952.cpp
python -Bu recheck953.py > q4.list
g++ -O3 -std=c++17 strict_d952.cpp -o d952
./d952 < q4.list > strict_d952.log
python -Bu recheck953.py check | grep -E '^(GRADE|positive N|N |OK |cpu)'
```
- recheck953.py: `af9a916de2ce0e5f2b50c3939cba56766181eb223b220e386cfe7a85ef4b7f67`
- strict_d952.cpp: `a51b231aaf3512642a438a297266b5a1fe2c83b5888f0f746ed423f1fad86b15`

### recheck953.py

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


def show(a,b,p=lambda j,l:True):
 for j in range(a,b+1):
  if p(j,d[j]):print(j,d[j])

def Q(V,k):return [V[0]]+[reduce(and_,x)for i in range(1,k+1)for x in combinations(V[1:],i)]
def sets(X):
 y=[0]
 for v in X:y+=[p^v for p in y]
 return y
def red(B,t):
 v=0
 while t:
  j=t.bit_length()
  if j in B:t^=B[j][0]
  else:q=1<<(j-1);v^=q;t^=q
 return v
I0=[1,18,21,27,34,14,16,5,10,17,28,33,35,23,26]
D={k:z[:]for k,op,p,g,z,bb in replay(1<<1180,23006)if k in [21829,21945,21946,21988,22018,22044,22331,22623,23006]}
ext=[D[pc][i]for pc,i in [(21946,7),(21945,9),(21988,9),(21988,15),(21988,23),(21829,30)]]
labs,ids,iv=np.unique(word([D[22331][i]for i in I0]+ext,range(21)),return_index=True,return_inverse=True)
m=len(ids)
assert m==9435
M=(1<<m)-1
def cp(x):
 t=unpack(x);assert np.array_equal(t,t[ids][iv]);return pack(t[ids])
Qx=[M]+[cp(D[22331][i])for i in I0]
a,b,c,e,h,r,O=[cp(D[22331][i]) for i in (16,34,21,18,1,27,14)]
j=cp(D[22623][9]);W=cp(D[23006][15]);oldX=[M,b,c,e,h,r,O]
lateHL=[W&v for v in [W,a,b,c,e,h,r,j]]
assert W==M^h^e^((e^j)&(r^((h^e)&(c^e^r))))
qL=[1,16,18,21,27,34,14,30,5,35,23]
V=[M]+[cp(D[21988][i])for i in qL]
assert len(le(V)[0])==12
gates={k:cp(D[21988][7]&D[21988][k])for k in [14,16]}
F0=cp(reduce(and_,[D[22018][i] for i in [21,1,27]]))
for line in d[22044:22074]:
 F0^=cp(reduce(and_,[D[22044][int(t[1:])] for t in line.split()[1:]]))
AUX=[reduce(and_,[w if y>>k&1 else M^w for k,w in enumerate(oldX[1:])])for y in range(64)]
assert sum(bool(x)for x in AUX)==47
HL=Q2(Qx+[x for x in AUX if x]+[W])
assert len(le(HL)[0])==469
word=np.zeros(m,dtype='u2')
for k,w0 in enumerate(V[1:]):word|=(np.unpackbits(np.frombuffer(w0.to_bytes((m+7)//8,'little'),'u1'),bitorder='little')[:m].astype('u2')<<k)
labels,i1,i2=np.unique(word,return_index=True,return_inverse=True)
assert len(labels)==465
u=V[:9]+[V[9]^V[10],V[11]]
Vfull=u+[V[9]]
arrs={(0,0):[24, 44, 28, 102, 184, 280, 92, 924, 801],(0,1):[24, 44, 38, 130, 80, 406, 92, 648, 565],(2,0):[24, 44, 64, 160, 164, 358, 92, 804, 921],(2,1):[24, 44, 72, 188, 164, 294, 92, 824, 901],(3,0):[24, 44, 72, 188, 164, 294, 92, 824, 901],(3,1):[24, 44, 4, 64, 164, 358, 92, 804, 921],(1,0):[24, 44, 72, 188, 164, 378, 92, 824, 901],(1,1):[24, 44, 64, 160, 164, 314, 92, 804, 921]}
def Eroom(arr):
 v=oldX[:]
 for i in [0,2,4]:v.append(expr(arr[i],v)&expr(arr[i+1],v))
 assert j==((expr(arr[6],v)&expr(arr[7],v))^expr(arr[8],v))
 return dict(enumerate(Qx[1:]+v[-3:]+[j]))

T0=[cp(D[21945][9]),cp(D[21946][7]),cp(D[21829][15]),cp(D[21829][30])]
Tx=sets(T0)
G6=cp(D[21988][35])
ZZ=[M,a,b,c,e,h,r,O,Qx[8],Qx[13],Qx[14]]
JZ=[Qx[0]]+list(Eroom(arrs[0,1]).values())
VV=[M]+[v for k,v in zip(qL,V[1:])if k!=30]

A=(e^r)&(h^c^b)
K=(e^c^r)&(h^a^c^b)
assert A^K==T0[1]
L6=[A,T0[2]^A,T0[3]^A]
g=T0[0]
D0=(h^g^L6[1]^r^L6[2])&(g^a^e^c^r)
E0=(T0[2]^e^c)&(h^A^r^b)
assert O==D0^E0^b^e^L6[1]^T0[1]
L6+=[D0,E0,K]
AB=sets([g]+L6)

TT=[T0[0],T0[2],T0[3]]
Xt=sets(TT)

sub=[Q2([Qx[0]]+list(Eroom(arrs[f,1]).values()))+lateHL for f in range(4)]
Vx=VV[:8]+[VV[8]^VV[9],VV[10]]
def qclass(V,HL,dg):return le(HL+Q(V,dg))[0]

def make(x0,yy,key,h0):
 H0=le(Q(x0,3)+h0)[0]
 Y=[red(H0,w)for w in yy]
 M4=[red(H0,reduce(and_,w))for w in combinations(x0[1:],4)]
 r=le(M4)[0]
 shift=[v.bit_length()-1 for w,v in r.values()]
 def cr(v):
  w=solve(r,v)
  if w==None:return -1
  return sum((w>>z&1)<<j for j,z in enumerate(shift))
 print('TYPE',key,len(x0)-1,len(H0),len(r),len(Y),*[cr(v)for v in Y],flush=True)
 print(*[cr(v)for v in M4],flush=True)
ct=sub[0]+Q2([M]+list(Eroom(arrs[0,0]).values()))+[a&h&W];L1,L2=T0[2:]


Z=VV+[T0[1]]
make(Z,Xt[1:],'S0',ct)
for i in range(2,8):
 kk=sorted(set([min(j,i^j)for j in range(1,8)if i!=j]))
 make(Z+[Xt[i]], [Xt[v]for v in kk], 'S'+str(i),ct)
 print('LABEL',i,kk)

for bit in range(4):
 y=L1^(g if bit&1 else 0);z=L2^(g if bit&2 else 0)
 assert solve(le(Q(Z+[y,z],3)+ct)[0],g)==None
 print('GRADE',bit,rr(Q(Z+[y,z],3)+ct,g))
print('cpu',time.process_time()-start_cpu)

if len(sys.argv)<2:raise SystemExit
def zsolve(x0,s):return solve(le(x0)[0],s)
def normalset(VP,inds):
 a0=[expr(v0,VP[1:]) for v0 in inds]
 X=sets(a0);P={}
 for i in range(1,16):
  for j0 in range(i+1,16):
   if j0>(i^j0):continue
   z=sum((((i>>p0&1)&(j0>>q0&1))^((j0>>p0&1)&(i>>q0&1)))<<w for w,(p0,q0)in enumerate(combinations(range(4),2)))
   assert z not in P;P[z]=(X[i]&X[j0],expr(i,inds),expr(j0,inds))
 return P,a0
def validate(s):
 _,tag,r,*inds=s.split()
 b0=int(tag[1:]);inds=list(map(int,inds[:4]))
 kk=sorted(set([min(j,b0^j)for j in range(1,8)if b0!=j]))
 goal=Xt[kk[int(r)]]
 vp=VV+[T0[1],Xt[b0]]
 P,a0=normalset(vp,inds)
 HH0=Q2(vp)+ct
 H0=le(HH0)[0]
 pre=red(H0,goal^reduce(and_,a0))
 HX=le(HH0+Q(vp,3))[0]
 print('TEST',b0,inds,'d4',red(HX,goal^reduce(and_,a0))==0)
 arm={p0:[red(H0,t&v)for v in vp[1:]]for p0,(t,t0,t1) in P.items()}
 # canonical translated rhs differs by Lambda^3
 n=0
 for pp,(p0,x,y1) in P.items():
  for qq,(q0,z,w0) in P.items():
   if pp>=qq or pp^qq in P:continue
   arr=arm[pp]+arm[qq];R,K=le(arr)
   sol=solve(R,red(H0,goal^(p0&q0)))
   if sol==None:continue
   res=(goal^(p0&q0)^expr(sol,[t&v for t in (p0,q0)for v in vp[1:]]))
   assert solve(H0,res)!=None
   n+=1
   print('OK',b0,inds,(x,y1,z,w0),'shift',sol&4095,sol>>12,'freedom',len(K),'d2',solve(le(Q2(vp))[0],res)!=None)
 print("N",n)

def checkPositive(s):
 _,tag,r,*inds=s.split()
 b0=int(tag[2:]);inds=list(map(int,inds[:4]))
 y=L1^(g if b0&1 else 0);z=L2^(g if b0&2 else 0)
 vp=VV+[T0[1],y,z]
 P,a0=normalset(vp,inds)
 HH0=Q2(vp)+ct
 H0=le(HH0)[0]
 pre=red(H0,g^reduce(and_,a0))
 HX=le(HH0+Q(vp,3))[0]
 print('TEST',b0,inds,'d4',red(HX,g^reduce(and_,a0))==0)
 arm={p0:[red(H0,t&v)for v in vp[1:]]for p0,(t,t0,t1) in P.items()}
 # canonical translated rhs differs by Lambda^3
 n=0
 for pp,(p0,x,y1) in P.items():
  for qq,(q0,z,w0) in P.items():
   if pp>=qq or pp^qq in P:continue
   arr=arm[pp]+arm[qq];R,K=le(arr)
   sol=solve(R,red(H0,g^(p0&q0)))
   if sol==None:continue
   res=(g^(p0&q0)^expr(sol,[t&v for t in (p0,q0)for v in vp[1:]]))
   assert solve(H0,res)!=None
   n+=1
   if n==1:print('OK',b0,inds,(x,y1,z,w0),'shift',sol&8191,sol>>13,'freedom',len(K),'d2',solve(le(Q2(vp))[0],res)!=None)
 print("positive N",n)


for s in '''HIT F_1 2 413 1145 2586 4608 2 24
HIT F_1 2 413 1145 3978 6032 2 24
HIT F_1 2 904 1145 2450 4608 2 25
HIT F_1 2 1020 1145 2450 4488 2 24'''.splitlines():checkPositive(s)

for s in '''HIT F_2 2 104 925 2464 4500 6 8
HIT F_2 2 104 947 2464 4500 6 8
HIT F_2 2 441 559 2132 4156 1 32
HIT F_2 2 501 559 2132 4156 1 32
HIT F_2 2 953 1141 2562 5616 2 25'''.splitlines():checkPositive(s)
for line in open('strict_d952.log'):
 if line.startswith('PL'):validate(line)
print('cpu',time.process_time()-start_cpu)

```

### strict_d952.cpp

```cpp
#include<bits/stdc++.h>
using namespace std;using L=uint64_t;using U=__uint128_t;
struct T {
 U a;L b;
 int pos()const {return L(a)?__builtin_ctzll(L(a)):a?64+__builtin_ctzll(L(a>>64)):b?128+__builtin_ctzll(b):-1;}
 T operator^(T t)const{return {a^t.a,b^t.b};}
 bool operator==(T t)const{return a==t.a&&b==t.b;}
};
T grid[8192],U1[8192],target[24],alpha[512][13],V1[512],Z[512][8192];
T parse(string s){T r{};for(char c:s){U h=U(L(r.a))*10+(c-'0');U y=U(L(r.a>>64))*10+(h>>64);r.a=L(h)|(y<<64);r.b=10*r.b+L(y>>64);}return r;}
struct B{
 T v[192];uint64_t ck[3]={};
 bool push(T a,int wr){while(1){int j=a.pos();if(j<0)return true;uint64_t k=1ULL<<(j&63);if(!(ck[j>>6]&k)){if(wr){ck[j>>6]|=k;v[j]=a;}return false;}a=a^v[j];}}
};
int n,t,d,nn,tcnt;string s,tag;bool skip[12];int valid[8192];
struct Ball{
  T v[192];int lab[192]; L ck[3]={};int ker[24],kw=0;
  inline bool push(T a,int &m,int wr){
    while(1){
     int j=a.pos();
     if(j<0)return true;
     uint64_t k=1ULL<<(j&63);
     if(!(ck[j>>6]&k)){
      if(wr){ck[j>>6]|=k;v[j]=a;lab[j]=m;}
      return false;
     }
     a=a^v[j];m^=lab[j];
    }
  }
};
struct vec{
 T c[12]; int mask=0;
};
int main(){
 while(cin>>s){if(s!="TYPE"){getline(cin,s);continue;}
  cin>>tag>>n>>d>>nn>>tcnt;
  assert(n<=13&&nn<=192);
  for(int j=0;j<tcnt;j++){cin>>s;skip[j]=s=="-1";if(!skip[j])target[j]=parse(s);}
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++)for(int l=k+1;l<n;l++){
   cin>>s;grid[(1<<i)|(1<<j)|(1<<k)|(1<<l)]=parse(s);
  }
  int cnt=0;
  if(n<11||n>12) continue;
  for(int i=0;i<1<<n;i++)if(__builtin_popcount(i)==3){
   for(int j=0;j<n;j++)alpha[cnt][j]=grid[i|(1<<j)];
   cnt++;
  }
  int qc[16]={},pc[16]={};valid[0]=0;
  for(int i=1;i<1<<n;i++){
   B f;int col=__builtin_ctz(i);
   for(int k=0;k<cnt;k++)f.push((V1[k]=V1[k]^alpha[k][col]),1);
   int a=i^(i>>1);valid[a]=0;
   for(int k=0;k<tcnt;k++)if(!skip[k]&&f.push(target[k],0)){qc[k]++;valid[a]|=1<<k;}
  }

  const int N=1<<11;
  int hit[16]={},sel=0;
  static T row[11][90],tab[3][16][90];
  static bool edges[2048][2048];
  bool face[2048]={};
  int count_2=0,count_3=0,acc[3]={};long long hist[20]={},nt=0; int cc[8]={},dd[8]={};
int ix[120][2];
  for(int i=1;i<N;i++)if(valid[i]){
    int p=31-__builtin_clz(i),u=0;
    for(int a=0;a<n;a++)for(int b=a+1;b<n;b++)if(a!=p&&b!=p){
     for(int j=0;j<11;j++){
      T val={};
      for(int x=i;x;x&=x-1)val=val^grid[(1<<a)|(1<<b)|(1<<j)|(x&-x)];
      row[j][u]=val;
     }
     ix[u][0]=a;ix[u][1]=b; u++;
    }
    for(int j=0;j<11;j++)for(int k=0;k<(1<<(j&3));k++)for(int s=0;s<u;s++)
       tab[j/4][k+(1<<(j&3))][s]=tab[j/4][k][s]^row[j][s];
    for(int j=i+1;j<N;j++)if((i^j)>j){
      int m=valid[i]&valid[j]&valid[i^j];if(!m)continue;count_2++;

      int q=31-__builtin_clz(j),ni=0,lab[13],idx[12],lut[512]={};
      for(int t=0;t<n;t++)if(t!=p&&t!=q){lab[t]=ni;idx[ni]=1<<t;ni++;}
      assert(ni==n-2);
      T M[11][11]={};
      for(int z=0;z<u;z++)if(ix[z][0]!=q&&ix[z][1]!=q){
      int a=lab[ix[z][0]],b=lab[ix[z][1]];
      M[b][a]=M[a][b]=tab[0][j&15][z]^tab[1][(j>>4)&15][z]^tab[2][j>>8][z];
      }

      B basis;
      for(int a=0;a<ni;a++)for(int b=0;b<a;b++)basis.push(M[a][b],1);
      int ok=0;for(int h=0;h<tcnt;h++)if((m>>h&1)&&basis.push(target[h],0))ok|=1<<h,cc[h]++;
      if(!ok)continue;
      for(int k=1;k<512;k++)lut[k]=lut[k&(k-1)]|idx[__builtin_ctz(k)];
      int jb=31-__builtin_clz(j);
      for(int x=1;x<512;x++){
       int l=lut[x];if(l<1<<(jb+1))continue;
       int o=ok&valid[l]&valid[l^i]&valid[l^j]&valid[l^i^j];if(!o)continue;
       Ball q1;
       int t=31-__builtin_clz(x);
       for(int b=0;b<ni;b++)if(b!=t){
        T w={};for(int a=x;a;a&=a-1)w=w^M[b][__builtin_ctz(a)];
        int u=1<<b;if(q1.push(w,u,1))q1.ker[q1.kw++]=u;
       }
       for(int h=0;h<tcnt;h++)if(o>>h&1){
        int val=0;
        if(!q1.push(target[h],val,0))continue;
        for(int k=0;k<1<<q1.kw;k++){
         if(k)val^=q1.ker[__builtin_ctz(k)];
         if(val<=x)continue;
         int ext=lut[val&511]|((val&512)<<2);
         int d0[8]={0,i,j,i^j,l,i^l,j^l,i^j^l};bool all=true;
         for(int k0:d0)all&=(valid[k0^ext]>>h)&1;
         if(!all)continue;
         cout<<"PL "<<tag<<" "<<h<<" "<<i<<" "<<j<<" "<<l<<" "<<ext<<'\n';dd[h]++;
        }
       }
      }
    }
   }
   cout<<"DONE "<<tag<<" "<<count_2; for(int h=0;h<tcnt;h++)cout<<" "<<qc[h]<<","<<cc[h]<<","<<dd[h];cout<<" cpu "<<clock()/1e6<<endl;
   memset(V1,0,sizeof(V1));
  }
}
```
