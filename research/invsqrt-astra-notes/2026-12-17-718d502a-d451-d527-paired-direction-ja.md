# 逆平方根36Q D451–527：共通に反転できる入力対から、持ち越し補正の二積分解を刈る

比較親は [D386](https://github.com/corcondor/gvqcc/blob/6dbe47a570093e0312ea02515d48c8fc12e70b92/research/invsqrt-astra-notes/2026-12-17-718d502a-d386-two-erasures-one-product-ja.md) 718d502a…、期待実行1,391.4375 paid、期待費用58,636.018456、36Q・33一般角・平均6T。**このノートの純減は0**。下記は実命令での候補生成と必要条件による棄却。公式は親の両salt PASS原票を使用し、失敗候補の公式再走・提出なし。PCはKickMix文字列・宣言込み1始まり、@Lは実行直前。

[前回の隣接キャリー](https://github.com/corcondor/gvqcc/blob/e929bbb1664f89293f1825b71d32bf68ef87ef08/research/invsqrt-astra-notes/2026-12-17-718d502a-d431-d443-paired-carry-projection-ja.md) では直接書込みの差を順に返せなかった。今回は値の代わりに、最後に支払う**測定位相の側**を変える。[KickMix §II.1 (1)・§III.1.3](https://arxiv.org/html/2610.23832v2#S2.SS1) のHMR符号・採点、[Soeken §II (3)–(4)](https://arxiv.org/pdf/2005.01778) のXOR・AND分解を使う。[ATG §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf) は実際に方向を運ぶ場所を変える着想に限る。以下の差分条件はこの回路モデルに対して導いたもので、幾何価格をpaidに置換していない。学術的新規性・Lean型検査は主張しない。

## 1. C12に実在する消失項と、返済できない1 CCZ

- L33022直前に E=q20⊕q26、A=1⊕q2⊕q5⊕q9⊕q20、B=q2⊕q5⊕q12⊕q8⊕q24⊕q26⊕q25⊕q35。E+2A+4B の入力数は [539689,488743,294379,488397,539670,586320,196254,0]、従って EAB=0。D453では既存の形式HMR評価でもこの3本は定数係数だけで積が零。末尾の独立コードは特定履歴による再演で、形式検証器の代替ではない。
- L33358の q8,q9,q24,q25 と L33386直前の q14=T₀、L33402直前の q23=P₀,q15=W₀ が7候補方向。L33716 の CX q25 q23 で S=P₀⊕q25 を残す。これを S′=P₀⊕1⊕q11⊕q35 に変える仮説。L34507の低側ラベル (1,q5,q6,q10,q11,q12,q20,q26,q33,q35,q31,q7,q8,q14,q9,S′) のビットマスク6、288、3816のパリティ積1個を使うと、旧q25は残りが二次位相。これだけなら親 L34513 CCX＋L34535 CCZ が1 CCZになりそうに見える。
- だがL35459のHMR q14 b1999までの低側ラベル（上記からq7,q11,q14を除く）で q14 を清算するには S′だと最小次数**3**。S′を単なるP₀と混同しない。7方向の127非空XORをSの代わりにした同じ清算モデルでは二次に落ちるのはマスク40=8+32、つまり元のSだけだった。この障害だけで高側を使う別返済・他の測定基底まで排除していない。

## 2. 保持側を変える

h=b1985（L33747 HMR q25）、t=b2010⊕b474（b2010はL33528 HMR q9）。h=1ではL34452で q9 を生成。L35087で桁上げq30を測定してL35092で q9 と交換する結果、L35415で CCZ q14 q31 q22 if b2001 相当が必要。q9 生成を遅らせて h=0 側の L35423–35436 のように桁上げを保てば、このCCZの粗利はh=1枝内0.5、全体0.25 paid（両 t で成功、独立等確率を仮定）。実装利益ではない。

q9 は L34513/34535 または L34628/34657 でも必要。従ってこの2 paidを q9 なしで置換する必要がある。候補に有利なように、L34967で生成してL35018で更新した桁上げを使える新位置へ補正を動かす。L34765の q7 も仮に保持。PCをまたぐ仮の座標は

- X = L34507 の q5,6,10,11,12,20,26,33,35,31,7,8,14,23 と L35019 の q30。L34956やL34965によるXOR変更は可逆として許す。Qᵢ(X) は実到達集合上の次数 i 以下の関数の張り。
- h=1,t=0/1で他の測定結果を0に固定。全3,133,452入力について親の2補正の実位相が Z=旧q25 と Z⊕σ であることを照合。σはL33528直前 q9 とL33530–33563の符号のXOR。Xの512語に圧縮しても同じ語内で差なし。さらに H として σ、q9生成後の低側12本の二次全体、h=0,t=1別枝のL34186の低側14本の二次全体まで**過大に**許した。この別枝を無料で同時実現できるとは仮定しない。実行履歴をここに固定した必要条件なので、この過大許可で落ちる形を全履歴候補にできない。別の測定履歴対応、非線形追加方向、外側の高桁まで含む合成は別モデル。
- 当初のD493/D499は新桁上げなし。128語射影で4次主部688,128平面×280分解を2標的に照合、追加の時刻付き二次方向10本を許しても該当なし（後者CPU60.75秒）。新桁上げありのD513/D519は中間列挙がファイル上限で停止し、列挙結果を証明に使わなかった。次のD525–527で**同じ2積仮説を別の必要条件で閉じた**。旧窓と新窓で候補数も違うので時間比は速度向上率としない。

## 3. 差分の必要条件

1 CCXで作った積を1 CCZで読み、アフィン再配線と無料Z/CZを使う形を、Z=(ab+e)(cd+g)+Q₂(X)+H で緩和。ここで変数はアフィン形式、加算はXOR。積を2本以上のCCZ制御に足しても同じ1積はアフィン基底変換で1制御に集約できる。新しい有料演算・新しい非線形座標・任意のT位相は対象外。

Z∉Q₃、H⊂Q₃なので a,b,c,d の各一次方向 l は lZ∈Q₄ が必要。各 l がabcdの因子なら l²=l だからである。Q₁からQ₄の階数は16,101,283,450、必要な核は定数を除き14次元。

さらに**q5=0断面**では、残る256語が実際に q11 だけ異なる128対になった。他のX座標は固定。w=q11 として、Zの差 D=Z(w=0)+Z(w=1) は60対で1。例は x=14 と911、22と1562（X座標での対で、36本全部が1ビット違いという意味ではない）。Q₂をこの方向で差分すると一次以下。ΔHも入れると一次＋ΔH は次元16、二次の張り72に含まれる。Dを二次に足すと73。

各積の二因子を取り直し、wを含むなら第1因子だけに w を置ける。両方が含むとき (a(w+b)+e)(c(w+d)+g) の差は ac(1+b+d)+ag+ce。因子外のe,gに含まれるw係数はa,cの定数シフトとe,gのアフィン変更に吸収可。片方だけなら a·cd のほかに a 又は c に一次を掛けた項と一次しか残らない。両方が含まなければ二次以下で矛盾。従っていずれも

**D ∈ ack + aQ₁ + cQ₁ + Q₁ + ΔH**。

Dが二次に入らないので a,c,k の一次部分は独立。Dの総和が奇数の実3次元アフィン平面では3方向すべてが独立である。これを36面で課し、最初の面の制限を単位行列に正規化して全3次元空間を重複なく列挙。D+ack∈Q₂のものが3,420空間。各3空間内の2空間は7通り。a,cの基底変更とkへのa,cの加算は上式の自由項に吸収できる。異なる2空間12,002種類、延べ **23,940件から通過0**。よって、この辞書でq9遅延に要る2 paid補正は作れない。C12全体が最適という結論ではない。次はL33747より前で実際に測定する関数を変え、Dそのものを変更する。

## 再演

Python 3.12 / NumPy 2.3.5 / KickMix 1.0.0。既存の親を strict_d386.kmb として同じディレクトリに置く。乱数なし、入力 x=1..3,133,452。下をUTF-8・LFで strict_d527.py として保存（SHA-256 8237497563510df7061524a5218bb51d4908d5ac49a5c35499e358a59a40593b）。`OPENBLAS_NUM_THREADS=1 nice -n17 python -Bu strict_d527.py`。独立版実測4.158秒（計測開始後から、起動・importは除く）。ログ終端 in/out 23940 0。全履歴の形式セマンティクスは認定親の原票と区別する。

```python
import numpy as np, kickmix as km, hashlib
from itertools import combinations
from operator import xor
from functools import reduce
from pathlib import Path
N=3133452
f='strict_d386.kmb'
assert hashlib.sha256(Path(f).read_bytes()).hexdigest()=='718d502a62d9e41dd51c332e5b48018690d6fc856d946b9376dcd47f9b4bf883'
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
from collections import Counter
def dim(B):return [u for u,v in le(B)[0].values()]
def span(B):return {expr(i,B) for i in range(1<<len(B))}
def poly(X,k):
 return [reduce(and_,row,X[0]) for h in range(k+1) for row in combinations(X[1:],h)]
def canon(R,v):
 for j in sorted(R,reverse=True):
  if v>>(j-1)&1:v^=R[j][0]
 return v
P=[5,6,10,11,12,20,26,33,35,31,7,8,14,23]
def cols(Q,ids):return [mask]+[Q[i]for i in ids]
for h,t in [(1,0),(1,1),(0,1)]:
 phase=0
 for j,op,p,on,q,b in replay((h<<1985)|(t<<2010),35019):
  if (h,t)==(1,0) and j==33022:
   E=q[20]^q[26];A=mask^q[2]^q[5]^q[9]^q[20];B=expr(sum(1<<k for k in (2,5,12,8,24,26,25,35)),q)
   print('EAB',np.bincount(word([E,A,B],[0,1,2]),minlength=8).tolist());assert not(E&A&B)
  if (h,t)==(1,0) and j==33358:s0=q[:]
  if (h,t)==(1,0) and j==33386:T0=q[14]
  if (h,t)==(1,0) and j==33402:P0=q[23];W0=q[15]
  if j==33528:sig=q[9]
  if 33530<=j<=33563:sig^=reduce(and_,[q[i]for i in p],mask)
  if j==33747:v=q[25]
  if not h and j==34186:Xf=cols(q,P)
  if h and j==34507:
   L=cols(q,[5,6,10,12,20,26,33,35,31,8,9,23]);X0=cols(q,P)
  if (h,t)==(1,0) and j==34507:old=cols(q,P[:-1]+[9]);paid=q[14]
  if h and j==35019:X0.append(q[30])
  if 34507<=j<=34764 and op in ('Z','CZ','CCZ','NEG') and on:phase^=reduce(and_,[q[i]for i in p],mask)
 if h:
  assert phase==v^(t*sig)
  if not t:x0=X0;late=L;v0=v
  else:assert x0==X0 and late==L and v0==v
U,I,J=np.unique(word(X0,range(1,len(X0))),return_index=True,return_inverse=True)
assert len(U)==512
def cp(z):
 a=np.unpackbits(np.frombuffer(z.to_bytes((N+7)//8,'little'),'u1'),bitorder='little')[:N]
 assert np.array_equal(a[I][J],a)
 return int.from_bytes(np.packbits(a[I],bitorder='little'),'little')
Y=list(map(cp,X0));Z=cp(v0);H=poly(list(map(cp,L)),2)+poly(list(map(cp,Xf)),2)+[cp(sig)]
q8,q9,q24,q25,q11,q35=[cp(s0[i])for i in (8,9,24,25,11,35)]
Wc=[q8,q9,q24,q25,cp(T0),cp(P0),cp(W0)]
Si=cp(P0)^Y[0]^q11^q35
w=list(map(cp,old))+[Si]
assert solve(le(poly(w,2))[0],q25^reduce(and_,[expr(m,w)for m in [6,288,3816]]))!=None
pre=list(map(cp,L[:-1]))
for k in [2,3,4]:
 if solve(le(poly(pre+[Si],k))[0],cp(paid)) is not None:print('shifted degree',k);break
alts=[j for j in range(1,128) if solve(le(poly(pre+[expr(j,Wc)],2))[0],cp(paid))!=None]
print('repayment',alts);assert alts==[40]
print("compressed",len(U),[len(dim(poly(Y,k)))for k in (1,2,3,4)])
R3=le(poly(Y,3))[0]
assert solve(R3,Z)==None and all(solve(R3,z)!=None for z in H)
R4=le(poly(Y,4))[0]
N0=le([canon(R4,y&Z)for y in Y[1:]])[1]
print("N0",N0)
V=[Y[0]]+[expr(i<<1,Y)for i in N0]
assert len(V)==15
lab={sum(((w>>i)&1)<<j for j,w in enumerate(V[1:])):i for i in range(512) if not (Y[1]>>i)&1}
assert len(lab)==256 and all(l^4 in lab for l in lab)
keys=sorted(l for l in lab if not l&4)
pairs=sorted((int(I[lab[l]])+1,int(I[lab[l^4]])+1,l)for l in keys if ((Z>>lab[l])^(Z>>lab[l^4]))&1)
print('witness',len(pairs),pairs[:2]);assert all((U[lab[l]]^U[lab[l^4]])==8 for l in keys)
def pull(x,c=0):return sum(((x>>lab[l^c])&1)<<k for k,l in enumerate(keys))
def dw(x):return pull(x)^pull(x,4)
Zv=[pull(z)for j,z in enumerate(V)if j!=3]
d0=dw(Z);Q1=dim(Zv);Q2=dim(poly(Zv,2));Q3=dim(poly(Zv,3));H1=dim([dw(y)for y in H])
assert len(dim(Q1+H1))==16 and len(dim(Q2+H1))==72 and len(dim(Q2+[d0]))==73

lab=[sum(((v>>i)&1)<<j for j,v in enumerate(Zv[1:]))for i in range(128)]
def triple(labels):
 from collections import defaultdict
 C={():set(labels)}
 for k in range(3):
  G=defaultdict(set)
  for ii,words in C.items():
   for a,b in combinations(words,2):
    v=a^b
    if ii and v.bit_length()<=ii[-1].bit_length():continue
    G[ii+(v,)].add(min(a,b))
  print('parallel',k+1,len(G),sum(len(v)for v in G.values()))
  C=G
 return C
P3=triple(lab)
J={v:i for i,v in enumerate(lab)}
C3=[dirs for dirs,words in P3.items()if any(sum((d0>>J[a^w])&1 for w in span(dirs))%2 for a in words)]
print('active D',len(C3))
vals=[i for i in range(1,8192)if all(any((x&i).bit_count()%2 for x in d) for d in C3)]
qcnt=Counter(sum(((v&m).bit_count()%2)<<j for j,m in enumerate(C3[0])) for v in vals)
print('good',len(vals),qcnt)

TR3=le(Q2)[0]
def iter3():
 vals0=set(vals)
 qv={x:expr(x<<1,Zv)for x in vals}
 C=[[v for v in vals if sum(((v&m).bit_count()%2)<<j for j,m in enumerate(C3[0]))==k]for k in [1,2,4]]
 for a in C[0]:
  for b in C[1]:
   if a^b not in vals0:continue
   ab=qv[a]&qv[b]
   for c in C[2]:
    if a^c not in vals0 or b^c not in vals0 or a^b^c not in vals0:continue
    if solve(TR3,d0^(ab&qv[c]))!=None: yield a,b,c
Ps=list(iter3())
print('C3 survived',len(Ps),Ps[:2])
def pairs_P():
 allp={}
 for p in Ps:
  li=sorted(span(list(p))-{0})
  for a,c in combinations(li,2):
   if a^c<c:continue
   k=next(x for x in li if x not in (a,c,a^c))
   allp.setdefault((a,c),[]).append(k)
 return allp
C2=pairs_P()
print('planes',len(C2),Counter(len(o)for o in C2.values()).most_common(14))
surv=tot=0
for (av,cv),Ks in C2.items():
 a=expr(av<<1,Zv);c=expr(cv<<1,Zv)
 R=le(Q1+[a&y for y in Zv]+[c&y for y in Zv]+H1)[0]
 for j in Ks:
  k=expr(j<<1,Zv);tot+=1
  if solve(R,d0^(a&c&k))!=None:surv+=1
print('in/out',tot,surv,'wall',time.monotonic()-start)
assert (tot,surv)==(23940,0)
```
