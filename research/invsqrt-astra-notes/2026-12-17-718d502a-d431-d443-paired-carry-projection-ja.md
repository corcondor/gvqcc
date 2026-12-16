# 逆平方根36Q D431–443：4行の先頭2積の拘束と、個々のキャリーが一致しなくてよい場合

2026-12-17 JST。親は [D386](https://github.com/corcondor/gvqcc/commit/6dbe47a570093e0312ea02515d48c8fc12e70b92)（SHA末尾を含む照合は下のコード）。期待実行 1,391.4375 paid・期待費用 58,636.018456・36Q・33一般角のまま。実KMB改版なし、全体の削減0、公式の再実行なし。以下は測定結果を全て0に固定した一つの合法履歴での**必要条件**と算術同値。履歴の取り替え、他の生存線、手順変更を許す全回路の不可能性ではない。

## 比較対象と考え方

[D265周辺](https://github.com/corcondor/gvqcc/commit/85efe099) はC12で既存非線形方向のうちどれを高位ピークまで残すかを調べた。[D418–427](https://github.com/corcondor/gvqcc/commit/0970b643c280c29c6dbe012d57e4bf174e9afb5e) は上位に書くq27出力を変えた。今回は先頭2積を**4行まとめて**調べ、さらに隣接2行で個別キャリーの一致を外した。線・時刻・後の観測を区別するという着想は [Arithmetic tensor geometry §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf)、積の形式は [Soeken II 式(4)](https://arxiv.org/pdf/2005.01778)。幾何学の価格を paid に換算していない。下の算術写像を通っても [KickMix §II.1 式(1), §III.1.3](https://arxiv.org/html/2610.23832v2#S2.SS1) のHMR符号・読出し・復元が別に要る。

## 実PCと固定出口の下界

宣言込みKMXの1始まり、各命令の**直前**の値。全3,133,452入力に対して先頭の q3⊕=q5、q26⊕=q35 を戻した L32012 で、(a,b,c,d,e,f,g,h,r,t,u,v,w,z)=(q3,4,19,2,5,6,10,11,33,12,16,20,26,35)。全16,384通りに到達、最少146入力。i=0…3 で

- pᵢ は L32012/32301/32605/32929 の積。L32043/32332/32637/32962 HMR直前のq23。
- (wᵢ,xᵢ) は L32026/32315/32620/32945 の (q23,q8)。積 cᵢ=wᵢxᵢ は上のHMR直前のq7。
- L32055/32342/32647/32973 で (q7,q9)=(Aᵢ,Bᵢ) を掛けてq15へ。x₄はL33286のq8。

すべての和は XOR。ρ=(w+z,1+v+w,t+v,t+r)、α=(a,b,c,d)+e、pᵢ=αᵢρᵢ、R=ef+er+fg+gh+hr。x₀=e+a+z+Σpᵢ+R、x₄=e+t+r+R。wᵢ+pᵢ と xᵢ+xᵢ₊₁+pᵢ はいずれもアフィン（式は再現コード）。αとρの8方向、Rの基となるe,f,g,h,rの5方向は独立。Rの交代行列は階数4。

**限定補題。** 1層目は上の14変数のアフィン形式同士の積 k 本。2層目はその結果・旧x₀・元のアフィン式だけを引数とし、層内再利用はしない。c₀,c₁,c₂,c₃とx₄を線形出力するなら合計8積以上。8積のとき1層目の二次斉次部分は元のpᵢの組に限る（下位項・順序の自由度は残る）。

証明。ブール環の次数随伴で高次成分を外積に書く。以下 pᵢ,R は二次部を表し P=Σpᵢ, X=P+R。cᵢ の四次部 Cᵢ=pᵢ∧(R+Σ_{j>i}pⱼ) は R を含む項が独立なので少なくとも4本の2層目が要る。1層目の積の二次部の張る空間を G、因子の線形部分の張る空間を W とする。四次部は X∧G + Λ⁴W に含まれる。

k≤3 と仮定すれば、Cᵢの非自明な和がΛ⁴Wに落ちる。最初の非零係数が i なら、三重の縮約で得る支持次元は 4+2(4−i)。実際 pᵢ の両軸を抜いてから1軸を抜けば R の4方向と j>i の対の全方向を得る。Rの一対と pᵢ の一方を抜けば pᵢ 自身の両方向も得る。dim W≤6 より i=3 だけ、Wは R の支持と p₃ の支持の和に等しい。しかし X∧G + Λ⁴W に p₀∧p₁ 項を作れず C₀ と矛盾。

合計8なら k=4。Cᵢ独立のためx₄は2層目を使えず、R または P がGに属す。R∈G の場合、Wを8対軸空間 U=span(α,ρ) へ射影すると次元≤4。したがって Λ⁴W の像は高々1次元。一方 Cᵢ の像は Σ_{j>i}pᵢ∧pⱼ の3次元。これと P∧Λ²U の共通部分は1次元しかない。実際、異なる対の片側軸同士の項は第三の対を含む項にそのまま現れるので使えず、P∧Σ λᵢpᵢ の i<j 係数 λᵢ+λⱼ が各行一定なら λ₁=λ₂=λ₃。3>1+1 の矛盾。ゆえに P∈G、P の階数8より W=U。R が掛かる成分を比較すれば各 pᵢ∈G。異なる対を2つ以上足したものは階数4以上で単一積ではないから主張が従う。□

## 個別キャリーを外す：非零の同値差はあるが、安い生成にならない

隣接 i,i+1 の局所記法に切替える。X=xᵢ、Y=Bᵢ、R=wᵢ、S=wᵢ₊₁、L=xᵢ+xᵢ₊₁+R、U=Aᵢ+cᵢ、H=Aᵢ₊₁+cᵢ₊₁、C=XR、D=(X+R+L)S。後段2積は G=(C+U)Y、J=(D+H)(Y+C+H+L)。個別のC,DでなくT=C+DとG,Jを観測し、q8の合成差を別に残す。

δ=(1+Y)(C+D+L) をCとDの両方に加えてもT,G,Jは同じ。Y=0 では J の2因子が入れ替わり、Y=1 なら δ=0。この差が非零の入力は3組順に 1,025,612 / 1,024,817 / 1,027,724、最初は x=6 / 7 / 3。位相は別で、例えば先頭行 L32050 は b121 でq7を、L32077は b474 で q7 q15 を読み、L32276でq7を測る。

r=1+αᵢ、s=1+αᵢ₊₁、b=ρᵢ、d=ρᵢ₊₁ とすると R=H+rb、S=b+sd、L=r+s+H。8座標 (X,Y,r,s,b,d,U,H) の256語すべてが3組とも到達した。最初の2積でq8の合成差の非線形部 P=rb+sd を張るモデルでは、Pの階数4より、最初の積は r,s,b,d 上の平面に限られる（どちらも入力のアフィン式の積とする）。Pを先に作る2積の交換とアフィン項の違いを除くと10組。

各組で既存の張る空間 W に対し、T,G,J の非零結合はどれも1積では出せない。残り4積なら中間方向 Z は1本だけ。その次に出す T,G,J の非零結合を F とすると、W を法として (i) F=Z+uv または (ii) F=(Z+u)v、u,v∈W。(i) F が W の二次評価空間に属すのは T のみ。評価核全解のうち交代階数4の持上げを二つの平面に分ける。(ii) v を定数項含め全列挙し Z+u は W の二次評価空間で線形に解き、階数2の持上げだけ残す。Z候補をW剰余でまとめると各組 23,20,20,20,92,20,20,20,20,20、計275。残りを1積ずつ同じ方法で厳密に閉じると、**親と同じ第1組のみ5通りの出力順・中間剰余**。そのZもCまたはD相当。随時HMRが必要となる実配線の前段で入換えを棄却。最初の2積でPを張らないスケジュールや、他の生存線・他の観測の共同変更は未判定。δ非零の発見だけで節約を主張しない。

## 再現

下のコードを UTF-8 LF に保存（末尾行改行あり）、親KMBを手元に置き `OPENBLAS_NUM_THREADS=1 python -Bu check443.py`。Python 3.12.16、NumPy 2.3.5、KickMix 1.0.0。乱数なし。コード本体SHA-256 `9c3a40a801add65901c7e992ba63d88fe61a44cf311acdb7c95b6b3624e976f4`。計時ラッパで既存環境の低優先度実行、PID 5（実行環境内）、壁時計 3.795 秒、CPU 3.830 秒、完了。途中再開なし。算術出力が区別する方向の判定であり、KMB全体の成功判定やLean証明ではない。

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
P0=[32012,32301,32605,32929]; C0=[32026,32315,32620,32945]; M0=[32043,32332,32637,32962]
p=[];c=[];x=[];w=[];d2=[];q9=[];d_f=[]
for j,g,p1,f1,Q,B in replay(0,end=33286,lines=d):
 if j==32012:
  q=Q[:];q[3]^=q[5];q[26]^=q[35]
 if j in [32055,32342,32647,32973]:d2.append(Q[9]); q9.append(Q[7])
 if j in C0:x.append(Q[8]);w.append(Q[23])
 if j in M0:p.append(Q[23]);c.append(Q[7])
 if j==33286:x.append(Q[8]);d_f.append(Q[9])
a,b,c0,d0,e,f,g,h,r,t,u,v,w0,z=[q[i]for i in (3,4,19,2,5,6,10,11,33,12,16,20,26,35)]
R=e&f^e&r^f&g^g&h^h&r
assert p==[(a^e)&(w0^z),(b^e)&(mask^v^w0),(c0^e)&(t^v),(d0^e)&(t^r)]
assert x[0]==e^a^z^expr(15,p)^R and x[4]==e^t^r^R
assert [x[i]^x[i+1]^p[i]for i in range(4)]==[a^b^w0^z,mask^b^c0^v^w0,d0^c0^t^v,d0^r^mask]
assert [a1^b1 for a1,b1 in zip(w,p)]==[u^w0,mask^v^z,mask^t^w0,v^r]
assert c==[w[i]&x[i]for i in range(4)]
m=word(q,(3,4,19,2,5,6,10,11,33,12,16,20,26,35))
print(len(np.unique(m)),np.bincount(m,minlength=16384).min(),time.monotonic()-start,flush=True)




for i in range(3):
 X,Y=x[i],d2[i];R,S=w[i:i+2];L=X^R^x[i+1];U=q9[i]^c[i];H=q9[i+1]^c[i+1];a1,a2=[mask^e^m for m in [a,b,c0,d0][i:i+2]];b1,b2=[w0^z,mask^v^w0,t^v,t^r][i:i+2]
 assert R==H^a1&b1 and S==b1^a2&b2 and L==a1^a2^H
 assert H==[q[16]^q[35],q[26]^q[35],mask^q[20]^q[26]][i]
 assert U==[q[34]^q[16],q[16]^q[35],q[26]^q[35]][i]
 W=word([X,Y,a1,a2,b1,b2,U,H],range(8));C=np.bincount(W,minlength=256)
 E=x[i]&R;D=x[i+1]&S
 assert d2[i+1]==Y^E^H^L
 delta=(mask^Y)&(E^D^L)
 assert ((E^U^delta)&Y)==(q9[i]&d2[i]) and ((D^H^delta)&(d2[i+1]^delta))==(q9[i+1]&d2[i+1])
 print(i,(C>0).sum(),C.min(),C.max(),delta.bit_count(),(delta&-delta).bit_length(),flush=True)

# The 8-variable reduction below is exact on 256 points.

from itertools import combinations
from collections import Counter
from functools import reduce
from operator import xor
def expr(m,V):return reduce(xor,(v for i,v in enumerate(V)if m>>i&1),0)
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
def wedge(k,n):
 M=[0]*n;J=list(combinations(range(1,n),2))
 for i in loc(k>>n):
  l,r=J[i];M[l]|=1<<r;M[r]|=1<<l
 U,K=le(M);return tuple(x[0]for x in U.values()) if len(U)==2 else ()
def factors(V,T,R=None):
 n=len(V);W=V+[x&y for x,y in combinations(V[1:],2)]
 if R==None:R=le(W)
 H,K=R;z=solve(H,T)
 if z==None:return []
 assert len(K)<18
 return [p for i in range(1<<len(K))if (p:=wedge(z^expr(i,K),n))]

D=list(range(256));O=(1<<len(D))-1
X,Y,r,s,b,d,U,H=[sum(((x>>i)&1)<<j for j,x in enumerate(D))for i in range(8)]
V=[O,X,Y,r,s,b,d,U,H]
R=H^r&b;S=b^s&d;L=r^s^H
A=X&R;B=(X^R^L)&S;T=A^B;G=(A^U)&Y;J=(B^H)&(Y^A^H^L)
P=r&b^s&d; F=[P,T,G,J]
def letters(z):return ''.join("XYrsbdUH"[i]for i in loc(z))
def anf(z):
 a=[z>>i&1 for i in range(256)]
 for i in range(8):
  for j in range(256):
   if j>>i&1:a[j]^=a[j^(1<<i)]
 return [letters(i) for i,v in enumerate(a) if v]

def spans(V,F):
 w=V+[x&y for x,y in combinations(V[1:],2)]
 R=le(w)
 return [(i,f)for i in range(1,1<<len(F))if (f:=factors(V,expr(i,F),R))]

def seq(L):
 v=[0]
 for x in L:v+=[x^y for y in v]
 return v
def pairs(V):
 n=len(V);v=seq(V)
 for i in range(1,len(v)):
  j=1<<i.bit_length()
  for k in range(j,len(v),j):
   for l in range(k,k+j//2):
    yield i,l,v[i]&v[l]
def options():
 V0=V[3:7]; A=V+[P]
 xx={}
 for i,j,h in pairs(V0):
  if solve(le(A)[0],h)!=None:continue
  if h^P in xx: continue
  if factors(V,h^P): xx[h]=i,j
 for h,t in xx.items():
  if not any(solve(le(A+[u])[0],h)!=None for u in list(xx)[:list(xx).index(h)]):
   yield h,t

def weighted(W):
 Q=W+[a&b for a,b in combinations(W[1:],2)]
 B=le(Q)[0];Q=[p[0]for p in B.values()]
 for i,u in enumerate(seq(W[1:])):
  if not i:continue
  for m,z in enumerate([u,u^O]):
   L=le(W+[z&t for t in Q])
   for j in range(1,8):
    n=solve(L[0],expr(j,F[1:]))
    if n!=None:yield j,i,m,n,L,Q

def avoid(R,z):
 for j in sorted(R,reverse=True):
  if z>>(j-1)&1:z^=R[j][0]
 return z
def initial(W):
 assert not spans(W,F[1:])
 E=le(W)[0];w=len(W);Q=W+[a&b for a,b in combinations(W[1:],2)]
 B=le(Q);ts=solve(B[0],T);hits={}
 assert [i for i in range(1,8)if solve(B[0],expr(i,F[1:])) is not None]==[1]
 for lam in seq(B[1]):
  k=ts^lam
  M=[0]*w;J0=list(combinations(range(1,w),2))
  for i in loc(k>>w):
   l,r=J0[i];M[l]|=1<<r;M[r]|=1<<l
  S=list(x[0]for x in le(M)[0].values())
  if len(S)!=4:continue
  for i,j,_ in pairs(S):
   v=expr(i,S);u=expr(j,S)
   Y0=expr(v,W)&expr(u,W)
   delta=solve(B[0],T^Y0)
   # choose full rank-2 factorization if this complementary lift fits any
   if any(wedge(delta^t,w)for t in seq(B[1])):
    key=avoid(E,Y0);hits.setdefault(key,[]).append(('T',v,u))
 for j,i,m,n,L,Q in weighted(W):
  for lam in seq(L[1]):
   z=expr((n^lam)>>w,Q);fi=factors(W,z,B)
   if fi:hits.setdefault(avoid(E,z),[]).append(('NG',i,m,fi))
 return hits

def quick(V,T,E=None,one=False):
 n=len(V);m=(1<<n)-1; e=sum(1<<(n*i)for i in range(n))
 if E==None:E=qspace(V)
 H,K,Z=E;z=solve(H,T)
 if z==None:return []
 def rows(k):
  a=0
  for j in loc(k>>n):a|=Z[j]
  return a
 initial=rows(z)
 a=[rows(j)for j in K]
 assert len(a)<23
 out=[]
 for x in seq(a):
  b=initial^x
  if not b:continue
  r=(b&-b).bit_length()-1;i=r//n;j=r%n
  p=b>>(n*i)&m;w=b>>(n*j)&m
  if ((b>>(i)&e)*w)^((b>>(j)&e)*p)==b:
   if one:return [(p,w)]
   out.append((p,w))
 return out
def qspace(V):
 n=len(V);jj=list(combinations(range(1,n),2))
 H,K=le(V+[V[l]&V[r]for l,r in jj])
 Z=[(1<<(n*l+r))|(1<<(n*r+l))for l,r in jj]
 return H,K,Z
def tree(W,choices,history,allresults):
 if not choices:
  allresults.append(history);return
 R=qspace(W)
 for i in range(1,1<<len(choices)):
  t=expr(i,[j for j,z in choices]);m=expr(i,[z for j,z in choices])
  H=quick(W,t,R,True)
  if H:
   k=i.bit_length()-1
   tree(W+[t],choices[:k]+choices[k+1:],history+[(m,H[0])],allresults)

for h,t in options():
 W=V+[P,h];hits=initial(W); out=[]
 for Z,opt in hits.items():
  a0=solve(le(W+[A,B])[0],Z)
  tree(W+[Z],[(T,1),(G,2),(J,4)],[(a0, opt[0])],out)
 print(t,len(hits),len(out),[(h[0][0]>>11,[j[0] for j in h[1:]])for h in out])
```
