# D867–874　符号の5次主部から4次の形と3次を一緒に拘束する

2026-12-17 JST。採用親 [D851](https://github.com/corcondor/gvqcc/commit/41ccc2a67b485db28e8cc09b3f3bf72f448433c3) SHA-256 `22b8439f7f9051f9098863e544591e3437f1f27f87ef5dac3960a84f4af0ee68`、36Q・33一般角・期待6T、**期待実行1,390.84375 paid、費用58,614.643456のまま。今回の全体改善0。** 新KMB・公式再実行・提出なし。PCは前報の生成元 [D553](https://github.com/corcondor/gvqcc/commit/b217c5a57d24f1f1bc5c47665d91b591e479ce0d) SHA-256 `e039347e769dfa4c62363bdcce1056e31cf54bc0c599e8f4a7d79dedf48c81cb` の宣言込みKMXで1始まり、値は命令直前。+はXOR。

## 問いと限定範囲

[Soeken §II (3)–(4)](https://arxiv.org/pdf/2005.01778)の積＋アフィン形式、[KickMix §II.1 (1)](https://arxiv.org/html/2610.23832v2#S2.SS1)の測定符号、[Kornerupほか §2.3](https://arxiv.org/html/2110.08973v3#S2.SS3)の一時変数の後始末を基にした。時刻と保持座標を分ける着眼は[ATG §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6108-L6145)。以下の具体的なブール商空間の判定は本実験で導出したもので、これらの原著からの引用定理ではない。

[D777](https://github.com/corcondor/gvqcc/commit/4dc1acd798bc9cac90a2ce790d0998cc480167f0)では5次と4次を使った。今回は[旧D764](https://github.com/corcondor/gvqcc/commit/115aa00b393d16d3c8b9712c760973c2ced07bcd)の1個のCCZの置換ではない。**最初の2積を自由に変え、後段の任意の47状態関数を補正に使えるようにした上で、3 paidの可否を調べる。** 4次の必要条件を満たすものが多数残るため、外積の形と、その同じ形で出る3次の項まで固定する。

- L21945 HMR q9 b1180、L21958 SWAP q7 q30。その後b1180=1で L21964 CCX q21 q1 q7、L21975 CCX q5 q7 q9、L21987 CCX q18 q9 q15、L22018 CCZ q21 q1 q27。L22074/22087/22103で消す一時積がある。候補はこの4→3。その他の符号は親と同じまたは下記辞書内で変更可。成功ならこの箇所の差は発火時1、期待0.5（追加費なしの場合）。
- 符号の支払い対象 f は **L22018の3線積とL22044..22073の各実Z/CZの和**。L22044までに一部のアフィン配線が戻るため、L21988での同番号の物理値を使わない。測定・遅延補正を含む全枝の後払いを勝手に消去しない。
- L21988の V=(q1,q16,q18,q21,q27,q34,q14,q30,q5,q35,q23) を11方向とし、同じ履歴（生b1180=1、他の生ビット0）で全3,133,452入力を評価。Vの支持465点。L22331の15方向 X=(q1,q18,q21,q27,q34,q14,q16,q5,q10,q17,q28,q33,q35,q23,q26) に q7@21946, q9@21945, q9,q15,q23@21988, q30@21829 を加えた支持9,435点へすべての評価列を引き戻す。代表点を1個ずつ取った後、元の全入力の列と再展開一致をassert。
- W=q15@23006。AUXはL22331の (q34,q21,q18,q1,q27,q14) 全47到達状態の各指示関数。Qₖは到達上の次数k以下の評価の張り（定数も含む）。後段辞書 H=Q₂(X,AUX,W) の階数469。**異なる時刻どうしの積も一部許した緩和であって、実配線で全部払えるという主張ではない。** D851の4つの固定辞書も別計数。b1180=1の履歴1本で不成立なら同じ辞書で全履歴を満たせないが、Hの外で支払う他時刻・別の非線形線・T・履歴再設計を否定しない。

## 1　5、4次の候補

Hの外で V 上のアフィンとZ/CZ、二入力積またはCCZを計3個まで許す。測定履歴固定。無料の位相を二つの中間積 P,Q を含むQ₂(V,P,Q) まで許す。3個目が二入力積ならそれが後の符号に寄与する部分は、二つの入力因子×既存線の1個のCCZと低次項にできる。2個以下のデータ積でも、1個以下しか使わなければQ₄(V)+Hに留まる。実際 f はこの空間の外（691→692）。

P=uv、Q=rs または Q=(P+A)z としてよい。両入力がPを含む場合もP²=Pで片側に片付く。最終三因子のP,Q係数を行基本変形し、差はQ₂(V,P,Q)へ入れる。5次の出る形は以下だけ。

1. 独立積で (P+B)(Q+C)h。5方向Π=⟨u,v,r,s,h⟩。
2. 従属積で (Q+B)LM。Π=⟨u,v,z,L,M⟩。
3. 従属積で (P+B)(Q+C)h。K=A+B として Π=⟨u,v,z,K,h⟩。

従って任意のΠの基底をπ₁,…,π₅として
```
f + π₁…π₅ ∈ H + Q₃(V) + Λ⁴Π + (Λ³Π)N
```
が必要（NはΠの6次元補空間、Λは平方の落ちる主部の記法）。実際に評価する際は基底の異なる4本または3本×補空間の1本の積を使う。次数下落する項も含めた真理値列でGF(2)消去する。

11方向の5平面3,548,836,819件。既約階段形の最初3行を15,425,715ブロックに分け、残り2行の双線形式をGray順で更新。H+Q₄(V) 商の下位64ビット通過33,554,592、全76ビット通過33,554,432。次に V の q5,q35 を q5+q35 の1方向にまとめた V′（233点）で全109,221,651平面を再分解。H+Q₃(V)+q5·Q₃(V′) で割った58ビットのうち最上位1ビットが5次。Q₄(V)=Q₄(V′)+q5·Q₃(V′) なので、この商の5次通過も33,554,432と等しく、V′の外に通過平面なし。4次の必要条件も課すと5,128平面。

V の11方向に戻し、H+Q₃(V) で割って純4次5列＋混合4次60列の係数を解く。商に落とすと同じ値を表す形が複数あるので核を全列挙。5,128平面は14,647,296個の持上げを持つ。

## 2　混合4次の形

混合4次を N の各座標に対応する6列、Λ³Πの10行の行列として見る。上の1はPCh+BQhから高々2方向、2はAzLMとuvzにアフィンを掛けたものから高々2方向。3では無料項の εPQ を含め、P²=P, A²=A により

```
(P+B)(Q+C)h + Q·M + εPQ + P·L
= P(1+K)zh + A(1+K)zh + PCh + (A+K)Ch
  + (P+A)zM + εP(1+A)z + PL .
```

よって混合4次は、添字⊥をN成分として

```
uvh ⊗ C⊥ + uvz ⊗ (M⊥+εA⊥) + Kzh ⊗ A⊥ .
```

階数は高々3。階数3なら列空間を5次元の補添字でΛ²Π*へ写すと、2次元 W₂*=⟨u*,v*⟩ と3次元 W₃*=⟨z*,K*,h*⟩ の直和、後者の一点K*を用いて ⟨u*∧v*,K*∧z*,K*∧h*⟩。該当する空間69,440個。実際には持上げ14,647,296個のうち階数4以上14,645,504、階数3が1,792、階数2以下0、さらにこの形で残るのは **12**。D851固定の f₀=b534+2b2713=0,1,2,3 の別辞書は平面78,71,72,43、持上げ3,136,1,360,2,656,1,040の全件で階数4以上。

## 3　4次から3次が強制される

上の階数3の空間の非零で分解可能な2形式は4本だけ。W₂*側の1本と、W₃*側の3本。和を取ると孤立した1本が特定できる（直和にまたがる非零成分の和は交代行列階数4）。これで両部分空間が決まり、消滅空間から U=⟨u,v⟩, W₃=⟨z,K,h⟩ が分かる。混合4次の列から Λ³W₃の係数 A⊥、および uv を除いた Lmix=h C⊥+z(M⊥+εA⊥) が定まる。

ここで **N因子を2本含む3次は A⊥·Lmix で決まる**。ε項から来る A⊥²z は次数2以下。Πの因子2本を持つ3次の曖昧さはΠ·Π·Vで許す。f から選んだ5次・純4次・P·Lmix・Kzh·A⊥・A⊥·Lmix をXORで引き、H+Q₂(V)+Π·Π·V に残差が入るかを調べた。Πの因子が1本でよい緩い判定は12件全通過だが、2本を要求すると **10件で階数529→530、2件で525→526。通過0**。例：ID607、持上げ6342649757157447839、A⊥マスク11、Lmix列[5,5,14,0,5,0]、Uの非零マスク[4,9,13]、W₃の非零マスク[5,11,14,19,22,24,29]。

したがって、この限定された後払い・入口・履歴での4→3は棄却。Vに含まれない上流積を作って渡す、支払いを別の実生成に載せる等は別問題。全回路の下界でも、Leanの型検査済み定理でもない。

## 4　再現手順

乱数なし、Linux、Python 3.12.16、NumPy 2.3.5、KickMix 1.0.0、g++ C++17。下のファイルを末尾改行込みで保存し、D553を strict_d553.kmb に置く。各プログラムの出力を次の入力にするので前のログがあれば再開できる。D868約36.23、D871約128.89、持上げ段約11.42、形判定約0.282 CPU秒（別々に測定、合計はコンパイル込み時間ではない）。D871元版は出力を5,000件で止めていたため残り128件を別収録。掲載版は出力上限のみ5,128に直した。D872初稿のreduce初期値、D874初稿の変数名衝突と純4次の差引きを修正した一体版。生成した2つの係数表、持上げ、3次判定を個別の実験結果に照合した。

```sh
export OPENBLAS_NUM_THREADS=1
python -Bu strict_d874r.py tables > tables.log
for i in 868 871 873; do g++ -O3 -std=c++17 strict_d$i.cpp -o d$i; done
./d868 <tables.log
./d871 <tables.log > strict_d871.log
python -Bu strict_d874r.py lift >strict_d872b.log
./d873 <strict_d872b.log >strict_d873.log
python -Bu strict_d874r.py check
```

SHA-256:
```
c6571519b495bb073ea217f052511bd81aef648aa74f0b5700c5aa0e47e99aa5  strict_d874r.py
ba74ed4e98828d12e633542053fa540e0c604acfd17e5440d26abb650deda078  strict_d868.cpp
150a5f807532efafa745ea5a4ddf99d267b5ae40572086904893d24cbcd00487  strict_d871.cpp（実行した出力上限5000版）
205b338e91001a52b07162b2b374f997ed3e90ec1ee2f2bf914a6d49ec5b3749  strict_d873.cpp
```

### strict_d874r.py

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
mode=sys.argv[1] if len(sys.argv)>1 else "tables"
def tab867():
 R=le(Q(V,4)+HL)[0];Z4=[red(R,pack(i2==k))for k in range(465)]
 B=le(Z4)[0]
 def comp(t):
  s=solve(B,red(R,t))
  assert s!=None
  return sum((s>>(k.bit_length()-1)&1)<<i for i,(z,k) in enumerate(B.values()))
 print('table',len(B),format(comp(F0),'x'))
 assert len(B)==76
 for k,w0 in enumerate(labels):print(w0,format(comp(pack(i2==k)),'x'))
 
def tab870():
 R=le(HL+Q(V,3)+[x&V[9]for x in Q(u,3)])[0]
 U=(word&255)|(((word>>8^word>>9)&1)<<8)|((word>>10&1)<<9)
 pts,t0,t1=np.unique(U,return_index=True,return_inverse=True)
 assert len(pts)==233
 codes=[red(R,pack(t1==k))for k in range(233)]
 bas=le([red(R,z)for z in Q(u,4)]+codes)[0]
 print('dimension',len(bas));assert len(bas)==58
 def comp(z):
  y=solve(bas,z);assert y!=None
  return sum((y>>(s.bit_length()-1)&1)<<i for i,(v,s) in enumerate(bas.values()))
 goal=comp(red(R,F0));assert goal>>57
 print('quartic',format(goal,'x'))
 for k,z in enumerate(codes):print(pts[k],format(comp(z),'x'))
 
if mode=="tables":
 tab867()
 tab870()
 sys.exit(0)
pics=[list(map(int,row.split()[1:6]))for row in open('strict_d871.log')if row.startswith('HIT')]
assert len(pics)==len(set(map(tuple,pics)))==5128
def tab872():
 def drop(Vroom,active,suff):
  R=le(Vroom+Q(Vfull,3))[0]
  codes=[red(R,pack(i2==k))for k in range(465)]
  terms=[red(R,z)for z in Q(Vfull,4)]
  bas=le(terms+codes+[red(R,F0)])[0]
  def comp(z):
   y=solve(bas,z);assert y!=None
   return sum((y>>(s.bit_length()-1)&1)<<i for i,(v,s) in enumerate(bas.values()))
  c=[comp(z)for z in codes]
  goal=comp(red(R,F0))
  print('SCOPE',suff,'R',len(R),'quartic',len(le(terms)[0]),'code',len(bas),'target',goal.bit_length(),'cpu',time.process_time())
  vl=[pack(np.unpackbits(np.frombuffer(z.to_bytes((m+7)//8,'little'),'u1'),bitorder='little')[:m][i1])for z in Vfull]
  def tab(b):
   a=[0]
   for v in b:a+=[w^v for w in a]
   return a
  ct=[tab(c[i:i+8])for i in range(0,len(c),8)]
  def syn(v):return reduce(xor,(ct[i][v0] for i,v0 in enumerate(v.to_bytes(59,'little'))if v0),0)
  z=tab(vl[1:])
  n=[]
  M=Counter()
  for k in active:
   D0=pics[k]
   w=[z[b0]for b0 in D0]
   E=[vl[j+1] for j in range(11) if 1<<j not in [v&-v for v in D0]]
   g=goal^syn(reduce(and_,w))
   cols=[syn(reduce(and_,s))for s in combinations(w,4)]+[syn(reduce(and_,s)&u)for s in combinations(w,3)for u in E]
   L,K=le(cols); hit=solve(L,g)
   M[len(L),hit!=None]+=1
   if hit!=None:
    n.append(k)
    print('LIFT',suff,k,hit,*K)
  print('SURVIVE',suff,len(n),M,'cpu',time.process_time())
  print('IDs',suff,*n)
  return n
 full=drop(HL,range(len(pics)),'relaxed')
 for f0 in [1,2,0,3]:
  if not full:break
  H=Q2([Qx[0]]+list(Eroom(arrs[f0,1]).values()))+lateHL
  n=drop(H,full,'physical'+str(f0))
 print('D872 complete',time.process_time(),time.monotonic()-start)
if mode=="lift":
 tab872()
 sys.exit(0)
assert mode=="check"
def dual(u1,u2):
 n=0
 for k0,L0 in enumerate(combinations(range(5),3)):
  i,jj=sorted(set(range(5))-set(L0))
  n^=(((u1>>i&u2>>jj)^(u1>>jj&u2>>i))&1)<<k0
 return n
Udual={dual(i,jj):(i,jj)for i,jj in combinations(range(1,32),2)if i^jj>jj}
assert len(Udual)==155
def ann(W):return [k for k in range(1,32)if all((k&w0).bit_count()%2==0 for w0 in W)]
def hodge(t):
 D0=sets(reducebasis(t))
 S=[i for i in D0 if i in Udual]
 assert len(S)==4
 q=reduce(xor,S)
 assert q in S
 U1=Udual[q]; W1=reducebasis([v for i in S if i!=q for v in Udual[i]])
 assert len(W1)==3
 U=ann(W1)
 W=ann(U1)
 assert len(U)==3 and len(W)==7
 back={0:0}
 for L0 in W:
  k1,k2,k3=ann([U[0],U[1],L0])
  back[dual(k1,k2)]=L0
 outA,outW=0,[]
 for n,s in enumerate(t):
  if s not in back:s^=q;outA^=1<<n
  outW.append(back[s])
 return outA,outW,U,W
G=reducebasis(HL+Q2(V)+list(gates.values()))
print('base',len(G),len(le(HL+Q2(V))[0]))
for line in open('strict_d873.log'):
 if not line.startswith('SHAPE relaxed '):continue
 k0,zz,rank0,bcode=map(int,line.split()[2:])
 assert rank0==3
 D0=pics[k0]
 w=[expr(b0,Vfull[1:])for b0 in D0]
 E=[Vfull[j+1] for j in range(11) if 1<<j not in [v&-v for v in D0]]
 g=F0^reduce(and_,w)
 tg=zz>>5
 lhs=[sum((tg>>(6*y+j0)&1)<<y for y in range(10))for j0 in range(6)]
 am,wl,U,W0=hodge(lhs)
 A=expr(am,E)
 Lmix=reduce(xor,[expr(k,w)&v for k,v in zip(wl,E)])
 P=expr(U[0],w)&expr(U[1],w)
 wq=[expr(k,w)for k in W0[:2]]
 K=expr(next(k for k in W0 if k not in [*W0[:2],W0[0]^W0[1]]),w)
 z=reduce(and_,wq)
 q4=[reduce(and_,s0)for s0 in combinations(w,4)]
 v0=g^expr(zz&31,q4)^(P&Lmix)^(A&K&z)^(A&Lmix)
 cc=G+[a0&b0&c0 for a0,b0 in combinations(w,2)for c0 in Vfull[1:]]
 res=rr(cc,v0)
 cc_all=le(cc+[a0&b0&c0 for a0 in w for b0,c0 in combinations(E,2)])[0]
 assert solve(le(G+Q(Vfull,3))[0],v0)!=None
 print('CUBIC',k0,'am',am,'Mw',wl,'U',U,'W',W0,'full',res,'partial',solve(cc_all,v0)!=None)
print('RESULT',time.process_time()-start_cpu)
```

### strict_d868.cpp

```cpp
#include<bits/stdc++.h>
using namespace std;
using L=uint64_t;using U=__uint128_t;
int pts[465],piv[5],seq[5][65],row[5],size0[5],pos[5][11];
L M[2048][8];U syn[465],goal;
long long ct=0,match=0,total=0,hits=0;
inline U parse(string w){U v=0;for(char c:w){v=v*16+(c<='9'?c-'0':c-'a'+10);}return v;}
void hit(int a,int b){
 match++;U z=0;int v=row[3],w=row[4];row[3]=a;row[4]=b;
 for(int k=0;k<465;k++)if(__builtin_parity(pts[k]&row[0])&&__builtin_parity(pts[k]&row[1])&&__builtin_parity(pts[k]&row[2])&&__builtin_parity(pts[k]&a)&&__builtin_parity(pts[k]&b))z^=syn[k];
 if(z==goal){
  hits++;if(hits<=5000){cout<<"Hit ";for(auto i:row)cout<<i<<" ";cout<<endl;}
 }
 row[3]=v;row[4]=w;
}
inline void sub(){
 ct++;L h[11][11]={};
 for(int j=0;j<8;j++){
  L x=M[row[0]][j]&M[row[1]][j]&M[row[2]][j];
  while(x){int k=64*j+__builtin_ctzll(x);x&=x-1;int t=pts[k];L z=syn[k];
   for(int a=t;a;a&=a-1){int i=__builtin_ctz(a);if(i<piv[3])continue;for(int b=t;b;b&=b-1)h[i][__builtin_ctz(b)]^=z;}
  }
 }
 L t[11];for(int k=0;k<11;k++)t[k]=h[piv[3]][k];
 for(int i=0;i<size0[3];i++){
  if(i){L *q=h[pos[3][__builtin_ctz(i)]];for(int k=0;k<11;k++)t[k]^=q[k];}
  L c=t[piv[4]]^L(goal);
  if(!c)hit(seq[3][i],seq[4][0]);
  for(int j=1;j<size0[4];j++){
   c^=t[pos[4][__builtin_ctz(j)]];
   if(!c)hit(seq[3][i],seq[4][j]);
  }
 }
 total+=size0[3]*size0[4];
}
void go(int a){
 if(a<5){for(int j=(a?piv[a-1]+1:0);j<7+a;j++){piv[a]=j;go(a+1);}return;}
 for(int i=0;i<5;i++){
  int n=0;seq[i][0]=1<<piv[i];
  for(int j=piv[i]+1;j<11;j++)if(find(piv,piv+5,j)==piv+5)pos[i][n++]=j;
  size0[i]=1<<n;
  for(int j=1;j<size0[i];j++)seq[i][j]=seq[i][j-1]^(1<<pos[i][__builtin_ctz(j)]);
 }
 for(int i=0;i<size0[0];i++)for(int j=0;j<size0[1];j++)for(int k=0;k<size0[2];k++){
   row[0]=seq[0][i];row[1]=seq[1][j];row[2]=seq[2][k];sub();
 }
}
int main(){
 string w;while(cin>>w&&w!="table");int n;cin>>n>>w;assert(n==76);goal=parse(w);
 for(int k=0;k<465;k++){cin>>pts[k]>>w;assert(cin.good());syn[k]=parse(w);
  for(int i=0;i<2048;i++)if(__builtin_parity(i&pts[k]))M[i][k/64]|=L(1)<<(k%64);
 }
 go(0);assert(total==3548836819LL);
 cout<<"RESULT "<<ct<<" "<<total<<" "<<match<<" "<<hits<<" cpu "<<clock()/1.e6<<endl;
}
```

### strict_d871.cpp

```cpp
#include<bits/stdc++.h>
using namespace std;
using L=uint64_t;
struct T {
 L w[4];
 T operator&(const T& o)const {return {w[0]&o.w[0],w[1]&o.w[1],w[2]&o.w[2],w[3]&o.w[3]};}
};
L r[233],goal;
T vars[1024],fifth;
L tab8[30][256];
int piv[5],fl[40],fi[40],code[5],other[5];
T row[5],p0[5][5];
L total=0,passed=0,fine=0,hm[58];
inline int odd(T x){return __builtin_parityll((x.w[0]&fifth.w[0])^(x.w[1]&fifth.w[1])^(x.w[2]&fifth.w[2])^(x.w[3]&fifth.w[3]));}
inline L values(T x){
 L v=0;
 for(int k=0;k<4;k++){L w=x.w[k];while(w){v^=r[(k<<6)+__builtin_ctzll(w)];w&=w-1;}}
 return v;
}
struct Basis{
 L h[64],mask=0;
 inline void add(L x){
  while(x){int t=__builtin_ctzll(x);if((mask>>t)&1)x^=h[t];else {mask|=1ULL<<t;h[t]=x;return;}}
 }
 inline bool has(L x){
  while(x){int t=__builtin_ctzll(x);if((mask>>t)&1)x^=h[t];else return false;}
  return true;
 }
};
inline void test(){
 total++;T a=row[0]&row[1]&row[2]&row[3]&row[4];
 if(!odd(a))return;
 passed++;Basis b;L tgt=values(a)^goal;
 T P[5][5];
 for(int i=1;i<5;i++)for(int j=0;j<i;j++)P[i][j]=row[i]&row[j];
 for(int i=3;i<5;i++)for(int j=2;j<i;j++)for(int k=1;k<j;k++)for(int l=0;l<k;l++)b.add(values(P[i][j]&P[k][l]));
 for(int i=2;i<5;i++)for(int j=1;j<i;j++)for(int k=0;k<j;k++){
   T m=P[i][j]&row[k];
   for(int h=0;h<5;h++)b.add(values(m&vars[other[h]]));
 }
 hm[__builtin_popcountll(b.mask)]++;
 if(b.has(tgt)){fine++;
   if(fine<=5128){cout<<"HIT";for(int x:code)cout<<" "<<x;cout<<" "<<__builtin_popcountll(b.mask)<<endl;}
 }
}
void plans(int i){
 if(i<5){for(int p=(i?piv[i-1]+1:0);p<6+i;p++){piv[i]=p;plans(i+1);}return;}
 int q=0,m=0;
 for(int j=0;j<10;j++){
  if(find(piv,piv+5,j)!=piv+5)continue;
  other[m++]=1<<j;
  for(int i=0;i<5&&j>piv[i];i++){fl[q]=i;fi[q]=1<<j;q++;}
 }
 for(int j=0;j<5;j++){code[j]=1<<piv[j];row[j]=vars[code[j]];}
 test();
 for(int j=1;j<1<<q;j++){
  int k=__builtin_ctz(j);code[fl[k]]^=fi[k];row[fl[k]]=vars[code[fl[k]]];test();
 }
 if(q>=21)cerr<<"progress "<<total<<" "<<passed<<" "<<fine<<" "<<clock()/1.e6<<endl;
}
int main(){
 string s;while(cin>>s&&s!="quartic");cin>>hex>>goal>>dec;
 assert(goal>>57==1);
 for(int k=0;k<233;k++){int x;cin>>x>>hex>>r[k]>>dec; assert(cin.good());
  for(int j=0;j<1024;j++)if(__builtin_parity(x&j))vars[j].w[k/64]|=1ULL<<(k%64);
  if(r[k]>>57)fifth.w[k/64]|=1ULL<<(k%64);
 }
 plans(0);
 cout<<"RESULT "<<total<<" "<<passed<<" "<<fine<<" cpu "<<clock()/1.e6<<endl;
 assert(total==109221651&&passed==33554432);
 for(int i=0;i<58;i++)if(hm[i])cout<<i<<":"<<hm[i]<<" ";cout<<endl;
}
```

### strict_d873.cpp

```cpp
#include<bits/stdc++.h>
using namespace std;
using V=__uint128_t;using M=unsigned;
V parse(string x){V n=0;for(char c:x)n=n*10+c-'0';return n;}
string decstr(V n){return n>=10?decstr(n/10)+char('0'+n%10):string(1,'0'+n);}
struct Lin{
 int r=0,a[4];
 void add(int u){
  for(int i=0;i<r;i++)u=min(u,u^a[i]);
  if(!u)return;
  for(int i=0;i<r;i++)a[i]=min(a[i],a[i]^u);
  int j=r++;for(;j>0&&a[j-1]<u;j--)a[j]=a[j-1];
  a[j]=u;
 }
 int code(){int t=0;for(int i=0;i<r;i++)t=(t<<10)|a[i];return t;}
};
int wedge(int a,int b){
 int z=0,i=0;
 for(int u=0;u<5;u++)for(int v=u+1;v<5;v++)for(int w=v+1;w<5;w++){
   int q=31^(1<<u)^(1<<v)^(1<<w),j=__builtin_ctz(q),k=31-__builtin_clz(q);
   z|=(((a>>j&b>>k)^(a>>k&b>>j))&1)<<i++;
 }
 return z;
}
unordered_set<int> ok[4];
int main(){
 vector<pair<int,int>> e;
 for(int i=1;i<32;i++)for(int j=i+1;j<32;j++)if((i^j)>j)e.push_back({i,j});
 assert(e.size()==155);
 for(int k=1;k<32;k++)for(int i=1;i<32;i++)if(i<(i^k))for(int j=i+1;j<32;j++)if(j<(j^k)&&j<(i^j)&&j<(i^j^k)){
   unsigned mask=0;for(int s:{0,i,j,i^j})mask|=(1U<<s)|(1U<<(s^k));
   for(auto [u,v]:e)if(!(mask&((1U<<u)|(1U<<v)|(1U<<(u^v))))){
    int a[8]={0,wedge(u,v),wedge(k,i),0,wedge(k,j)};
    a[3]=a[1]^a[2];a[5]=a[1]^a[4];a[6]=a[2]^a[4];a[7]=a[3]^a[4];
    Lin h;h.add(a[1]);h.add(a[2]);h.add(a[4]);ok[3].insert(h.code());
    for(int r=1;r<8;r++){
     ok[1].insert(a[r]);
     for(int l=r+1;l<8;l++)if(l<(r^l)){Lin t;t.add(a[l]);t.add(a[r]);ok[2].insert(t.code());}
    }
   }
 }
 ok[0].insert(0);
 cout<<"shapes ";for(auto &t:ok)cout<<t.size()<<" ";cout<<endl;
 int table[4][32768][6]={};
 for(int k=0;k<4;k++)for(int u=1;u<32768;u++)for(int p=u;p;p&=p-1){int y=k*15+__builtin_ctz(p);table[k][u][y%6]|=1<<(y/6);}
 string line;map<string,array<long long,6>> cnt;map<string,set<int>> planes;
 while(getline(cin,line)){
  if(line.substr(0,4)!="LIFT")continue;
  istringstream is(line);string a,type,n;int id;is>>a>>type>>id>>n;
  V m=parse(n);vector<V> b;
  while(is>>n)b.push_back(parse(n));
  auto &t=cnt[type];
  for(int i=0;i<(1<<b.size());i++){
    if(i)m^=b[__builtin_ctz(i)];
    uint64_t w=m>>5;
    int *h=table[0][w&32767],*j=table[1][(w>>15)&32767],*l=table[2][(w>>30)&32767],*o=table[3][(w>>45)&32767];
    Lin B;for(int u=0;u<6&&B.r<4;u++)B.add(h[u]^j[u]^l[u]^o[u]);
    t[B.r]++;
    if(B.r==4||!ok[B.r].count(B.code()))continue;
    t[5]++;planes[type].insert(id);
    if(type!="relaxed"||t[5]<=24)cout<<"SHAPE "<<type<<" "<<id<<" "<<decstr(m)<<" "<<B.r<<" "<<B.code()<<"\n";
  }
 }
 for(auto [ty,c]:cnt){
  cout<<"SUMMARY "<<ty<<" planes "<<planes[ty].size()<<" ranks ";for(auto a:c)cout<<a<<" ";cout<<endl;
 }
 cout<<"CPU "<<clock()/1e6<<endl;
}
```
