# 逆平方根36Q D724–738　測定位相を避ける座標を選んだときのデータ復元の壁

2026-12-17 JST。[認定D553](https://github.com/corcondor/gvqcc/commit/b217c5a57d24f1f1bc5c47665d91b591e479ce0d) SHA-256 `e039347e769dfa4c62363bdcce1056e31cf54bc0c599e8f4a7d79dedf48c81cb`、36Q・33一般角・期待6T。**採用差0、期待実行1,391.34375 paid、期待費用58,632.643456のまま。** 実KMBの親からの棄却証明だけで、新規の公式検証・公開バイナリ・提出はない。

## 1　変更した条件

[D723](https://github.com/corcondor/gvqcc/commit/e8e3ee3476881be4b0a25cf5d28e4cdd77ff9c25) はL21405での HMR q7 b2147 を残して三時点の符号を払う試み。今回はそのHMRを先にしないことで、H=q7@21405を、L21473で物理的に重ね書きする。PCは親KMXの宣言を含む1始まり、@は実行直前、加算はXOR。失敗を安価に判定するため、元のb2147や新規測定による**全ての位相返済と補助線幅を免除**し、データだけを先に調べた。これは候補を有利にする緩和。

- L21467 CCX q18 q20 q14、L21471 CX q14 q8、L21472 CX q14 q1、L21473 CCX q1 q8 q7、L21474 CX q14 q1、L21475 CX q14 q7。親のL21485直前の (q15,q30,q14,q7)=(T,W,V,U) と置く。
- 案1：L21473前に CX q7→q27,q26,q23。L21486以後、L21519–21525の直書きを選んでq7を測らずq14を消す。L21587で親比の差は q26,q27 が H、q7はU+H。後述の19変数上で δ=0x50040。ほかのδは物理合成を主張せず座標の緩和。
- 案2：L21472直前に CX q7→q1,q14。積の両因子は元のままで、L21475直後はq7=U、q14=V+H。S0の同じ直書き後q7を消し、q14を残す。L21587の差はq1,q8がH、q14はV+H。代替の保存値としてV+HにT,Wを任意に加えた4案も検査。
- 次のデータ生成で親が払っている積は L21590,21600,21614,21707,21741,21773 の6件。目標は少なくとも O=q14@21946 をこの6積以内で再現すること。Hの測定をやめても他の生ビットが絡むため、3補正の発火率をそのまま足したり、データ差だけを見て全回路の削減とはしない。

## 2　証人と範囲

[Çalık–Turan–Peralta, BFA2019 PDF pp.10,14–15](https://csrc.nist.gov/CSRC/media/Presentations/mc3and4/images-media/20190620-BFA2019--MC3and4--RPeralta.pdf#page=10)、[過去のD240](https://github.com/corcondor/gvqcc/blob/84ffc67ae9b00e22744dcf8a477ea0c6a75d205a/research/invsqrt-astra-notes/2026-12-16-f645cb0c-d238-d241-opposing-differences-ja.md)の2k方向と線形構造を、今度は穴を含む別の座標の全方向に適用した。[ATG §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6108-L6145)はどこに値を置き、どこから不要かを選ぶ動機だけで、同論文の価格をpaidに読み替えない。[KickMix §II.1 (1), §III.1.3](https://arxiv.org/html/2610.23832v2#S2.SS1)の履歴をすべて0に固定。新回路が任意の共通履歴で同じデータを返すなら、この履歴でも必要である。履歴の再符号化、Bの外にある既存の非線形値を読む経路、別の出口契約については証明していない。

BはL21587の q35,16,34,21,18,1,27,9,11,6,5,10,33,12,20,8,26,23 と、最後に保持値1つの計19ビット。案1は末尾をUとしてBにHδを加える。案2は差の入った18本に保存値を添える。親で全3,133,452件を走査し、(H,元の18本,U)が等しい各群から最初の1件を取り、互いに異なる45,566件を反証の部分集合Rとした。未選択入力での関数の一意性は不要。

二入力積kと無料アフィンで出せる任意の出力は O(v)=L(v)+G(Av) と書け、初期線形形式を各積の両因子から取り出すと rank A≤2k。従って ker A の全方向 d で、v,v+d∈R の時 O(v)+O(v+d) は定数。定数の値を固定する必要はない。c(v)をR上で(−1)^O、それ以外0、b=|c|とし、ρ(d)=Σ b(v)b(v+d)、σ(d)=Σ c(v)c(v+d)を整数Walsh変換で正確に求めた。許される方向は |σ|=ρ。**ρ=0の方向も全て許して**、k=6なら少なくとも2^(19−12)=128方向ないといけない。許容集合が部分空間だとは仮定しない。

|座標|単射・入力条件|O単独の許容方向|全3出力同時|
|---|---|---:|---:|
|案1|δ₆=δ₁₈=1の131,072中、45,566点で単射の16案|全て28（空16を含む）|28|
|案2 x=4,5,6,7|末尾V+HにT,Wをxの下2bitで追加|108,64,98,60（各空24）|全て56|

案1の16個は0x40040,0x40140,0x4fec0,0x4ffc0に0x00000,0x10000,0x20000,0x30000を各々足したもの。単射要件を外すなら非単射群は別検討。共同出力はOに加え案1はq27,q7、案2はq8,q7で、いずれもL21946直前。O単独で既に全案128未満なので、この辞書で6積以内は不可。以前の次数による判定だけでは落ちなかったx=6,7も落ちた。**7積で可能と証明したわけではないし、全回路の下界でもない。** 次はHを固定の19座標に混ぜず、Oとq7をどう一緒に出すか、さらにq7の値そのものをなくせるかに分ける。

## 3　再現

Linux、CPython 3.12.16、NumPy 2.3.5、KickMix 1.0.0。乱数なし。下のコードをUTF-8/LFで `strict_d738.py` とし、上記SHAと一致する手元の親を `strict_d553.kmb` として同じ場所に置く。`OPENBLAS_NUM_THREADS=1 python -Bu strict_d738.py | tee strict_d738.log`。再開は同コマンド、途中保存不要。ソースSHA-256 `0f31eb7aba7a44d273e93a1afe261bd7297a874c5a2748071fe48d2bdeecdb14`、起動2026-12-16 23:06:00 UTC、CPU4.024秒・壁4.057秒。Z q0 はデータだけの走査で位置を保つためのプレースホルダであり、位相等価な置換ではない。Lean型検査・全履歴採用検査はしていない。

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

places=[21405,21485,21587,21590,21600,21614,21707,21741,21773,21780,21830,21863,21945,21946]
Q={}
for j,op,p,g,q,b in replay(0,max(places)):
 if j in places:Q[j]=list(q)
H=Q[21405][7];q=Q[21587];u=Q[21485][7]
Y=[11,6,5,10,33,12,20,8,26,23];A=[35,16,34,21,18,1,27]
P=Q[21946]
X=[H]+[q[k]for k in A+[9]+Y]+[u]
v,ib=np.unique(word(X,range(len(X))),return_index=True)
assert len(v)==45566
def project(x):return pack(unpack(x)[ib])
def shift(case):
 z=d[:];z[21405]='Z q0'
 z[21486:21537]=['Z q0']*(21519-21486)+d[21519:21526]+(['HMR q7 b2361']+['Z q0']*10 if case==2 else ['Z q0']*5+d[21531:21535]+['Z q0']*2)
 if case==1:z[21473:21473]=['CX q7 q27','CX q7 q26','CX q7 q23']
 else:z[21472:21472]=['CX q7 q1','CX q7 q14']
 for j,op,p,g,r,b in replay(0,21591-case,lines=z):
  if j==21591-case:
   eps={k for k in range(36)if q[k]!=r[k]}
   assert eps==({26,27,7} if case==1 else {8,1,14})
   for k in eps:
    assert r[k]==H^(u if k==7 else Q[21485][14]if k==14 else q[k])
   return list(r)
S=[Q[21485][i]for i in [15,30,14,7]];S[2]^=H
def fwht(W):
 W=W.astype('i8')
 n=W.size;assert n and not n&(n-1)
 for k in range(n.bit_length()-1):
  a=W.reshape(-1,2,1<<k);l=a[:,0,:].copy();r=a[:,1,:].copy()
  a[:,0,:]=l+r;a[:,1,:]=l-r
 return W

def corr(w):
 r=fwht(fwht(w)**2);assert not np.any(r%(1<<19))
 return r>>19
def joint(a,targets):
 assert len(np.unique(a))==len(a)
 T=np.zeros(1<<19,dtype='i8');T[a]=1
 R=corr(T);Z=(R>=0);L=[]
 for z in targets:
  T[a]=1-2*unpack(z)[ib].astype('i8');u=corr(T)
  assert np.all(abs(u)<=R)
  I=abs(u)==R;L.append(int(I.sum()));Z&=I
 return int((R==0).sum()),L,int(Z.sum())
def low(x):
 return x>>1
l=low(v);h=v&1;z=np.zeros((2,1<<19),dtype='i8');z[h,l]=1
cw=fwht(fwht(z[0])*fwht(z[1]))>>19
D=np.arange(1<<19,dtype='u4')
ok=D[(cw==0)&((D&0x40040)==0x40040)]
print('deltas:',len(ok),list(map(hex,ok)))
r=shift(1)
assert np.array_equal(l^h*0x50040,word([r[k]for k in A+[9]+Y]+[r[7]],range(19))[ib])
for delta in ok:
 a=l^(h*delta)
 print('1',hex(delta),joint(a,[P[14],P[27],P[7]]))
r=shift(2)
for x in range(4,8):
 a=word([r[k]for k in A+[9]+Y]+[expr(x,S)],range(19))[ib]
 print('2',x,joint(a,[P[14],P[8],P[7],P[8]^P[7]]))
print('cpu,wall',time.process_time()-start_cpu,time.monotonic()-start)

```
