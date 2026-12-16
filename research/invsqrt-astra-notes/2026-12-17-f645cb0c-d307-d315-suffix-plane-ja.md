# 逆平方根36Q D307–315：XORしか読まない2線をどこまで圧縮できるか

比較親は[D193・原票と実装](https://github.com/corcondor/gvqcc/commit/e1cb722adf64fd12b44690e302e95e7ecd2093d1) の f645cb0c6e62aa292a882d8f3cb516e2b0807096f705940e324e795c88835000。KMXの宣言23行を含む1始まり、@L は命令直前。3,133,452入力のビット列を使うが、以下は指定したHMR履歴と指定した低位座標による必要条件。全履歴での新しい合格作はない。**採用差0、1,391.71875 paid / 58,646.143456のまま**。追加の公式試験や提出なし。

## 何を変えたか

* [D302b–306](https://github.com/corcondor/gvqcc/commit/2269ca512972a8ec20af6cc4e2d13eca5f991786) はq11が初めて積へ入る時刻の対極化を使った。今回はその後に実在する別の制御値を許し、過去に消した積まで一旦無料で与えて必要条件を作った。
* [D263–276](https://github.com/corcondor/gvqcc/commit/dc490f4f303cd7efeff10e77d5f24e4ccc08b0b8) のq8⊕q9、q25先送りやq10単独の保持ではなく、q6⊕q10と4本のスケール線を一緒に符号化した。旧q8/q9は再走していない。既存の二次補正を一つずつ探す代わりに、2つの係数条件を同じ未知関数で解いた。
* [PR #652](https://github.com/corcondor/gvqcc/blob/fe718208437bf78b64b3d25756a9064e21b6c610/research/invsqrt_joint_measurement_syndrome/JointSyndrome.lean) の履歴基底の可逆変換だけでは、HMRより前へ未知ビットを送れない。[旧検討の実装・棄却と資料の比較](https://github.com/corcondor/gvqcc/commit/1543a0ad205d5512b8b6a4b6dccdba3b54239758) と [D277–279b](https://github.com/corcondor/gvqcc/commit/3f98e0e97df89c786c0bdc7e4a41b151045be24b) の固定返済を区別した。参照した箇所でありリポジトリの全履歴通読の主張ではない。
* [Khattarほか §II.1(1), §III.1.3](https://arxiv.org/html/2610.23832v2#S2.SS1) から測定ごとの条件付き符号と全体費用、[Soeken (4)](https://arxiv.org/abs/2005.01778) からXOR–AND表現、[ATG §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf) から最後に読む位置でラベルを別の座標へ返す方針を使った。幾何価格はpaidでなく、以下は商環上の個別判定である。

## D307–308：別の時刻の積を許す

L25598 CCX q19 q2 q9 の両因子 x,y と L25609 CCX q24 q9 q23 の制御 s、q9の差分 d に対し V=s(xy⊕d)。x,y にそれぞれ 1⊕s を独立に加えても V は不変。3非自明案は18,137ラベルのうち4,538 / 4,537 / 4,525ラベルで最初の積を変えたが、いずれも旧 q9@24398 の符号 B を無料化できない。

そこで H=pq を任意の新しい積にした。S は16線、定数と旧非線形6方向を全部許した23次元、Z=S+span(V)。Qk(S) は次数k以下の評価空間。本モデルで V∈Q2(S)+H·S、B∈Q2(Z)+H·Z なら、p,q,p⊕q は同時に uV∈Q3(S), uB∈Q3(Z) を満たす。p²=p だからである。Q2/Q3 の次元は S で233/1291、Z で255/1496。許容 u の次元は4と3、共通部分は定数だけ。非定数積は作れず、1つ目の積の全平面探索を省いた。V固定またはS外の新ラベルはこの限りでない。

## D309–310：q6⊕q10と指数

L32012から見て、L33363–33369 と L33377–33378 の算術で問題になるのは q6⊕q10。一方、途中のCZは両線を個別に読む。最初に q10 の差が直接出る積は L33717 CX q33 q10 の直後、L33718 CCX q5 q10 q7。ここまでのデータで q10=t を消す候補を、q6←q6⊕t、(q13,q17,q28,q29)←s⊕mt（下位bitがq13）とした。L33286の9線とスケールの射影は3,670ラベル。m=8..14 各々3,669で衝突し、x=47の相手は順に1071937,267985,66997,16750,4721,1250,503。m=15だけ3,670を保つ。これは可逆実装の証明ではない。

低位11線、2つのXOR、符号化した4線、L33418のq14,q23,q15と定数をXとする。後述のM,U,Cに対して M,U,C⊕t,R=q30@34018 を要求、個別の t の再生は要求しない。dim X=21、Q2=202、Q3=881。非零15結合はすべて3次。初めの潜在積H、次の1積でこのうち1つを作るには、あるアフィン片側で出力がアフィン、反対側でH⊕アフィンにならねばならない。両因子へ H を入れてもH²=Hなので同じ。関数fをアフィンにする切断 h には hf∈Q2(X) が必要。反対側では H の両因子の全ての持ち上げを算出した。

2積目までに得られたのは M⊕C⊕t の11面だけ。Mの単独値さえ不要とする緩和でも、この11面から追加3積でU,Rを作れない。最初を潜在積とすると、R, U⊕R のアフィン片側は0。Uの片側がアフィンでも他側が2次にならない。**初めの2積でこの出力を作る構造に限定**。潜在積を2個先行させる回路を閉じたことにはならない。

## D311：値の配置と2つのHMRを同時に変える

以後 t は元通り。q_i は L33716 時点。積は論理AND、+はXOR。

    M = q7@33724 = (q5+q12)(q10+q33)+q5+q10+q33
    π = q5+q12+q20+q33
    U = q8@33735 = q20 + π(M+q20)
    C = q14@33753 = q10 + (q5+q10)(q5+q33)
    F = M+C = (q12+q33)(q10+q33)
    A = q14@34223   B = q23@34258   W = M+B

L33718とL33748に同じδを載せれば F は変わらない。q7=H=M+δ とする。L33735で q23 にも同じ差が乗る。π固定だとπ=1の256ラベル上で H=M が必要、同じ側だけでBの無料位相階数が38→39。よって **L33729 の積そのものも変えた**。

XはL33716の低位生存13線＋定数、D=X+span(F)。YはL34258の低位から q23,q7 と条件付き q30 を除いた11次元。9ビットの全512ラベルを使う。元の3積を超えず F,U を得る回路のうち、Fを先に与え、1つの潜在積Pとそれに続く1積からUを得るものを検査。D309の両側条件は U∉Q2(D) のときに使う。164因子面。Hには P+D+span(U) または D+span(U) を許す。Yの違いを同一視して4,416類、うち H∈Q2(Y) は36類、さらに W∈Q2(Y+span(H)) は0。U以外の後続ラベルを増やすモデルは除外していない。

## D312–315：既払のL33850を保持し、後で消す線を変更する

b1985=1の枝に限る。T=q25@33824、E=q9@33975、V=Y+span(E)、XはL33824でq25以外の低位生存線とE、定数。実命令は L33832 CCX q25 q15 q9、L33850 CCX q25 q15 q24、L33884 CCZ q25 q15 q24、L33975 HMR q24 b1993。候補はL33850で別の値を作り、L33975でq7やq23を先に消して高位を跨ぐ。目標はL34265 CCZ q5 q12 q6 if b2008 をb1985=1のとき省くこと（両ビット独立均等なら粗利1/4）。

Aを高位キャリーに固定、残り2方向を M,W と新しい1積の張る空間から選ぶ。新しい積が1個なら、2方向のうち少なくとも1方向は M,W,B のいずれか。以前の低位q11は終端には無料で持ち込まない。ここでの消去モデルはAに関係する方向を先に清算、その後に2方向を順に無料消去する。

- M を残す場合、最後に残るもう1つの値 H は Q2(V+M) で返す必要がある（M自体が Q2(V)）。すると A∈Q3(V+M) が必要だが最小4次。
- G=W または B を残す場合、そのどちらも単独では Q2(V) でない。よって H∈Q2(V) を最後に返す。W=uH+Q2(V)、A=vH+Q2(V+G) の**同じ H** を求める。u∈V、v∈V+G。左右の行列を同一の列で縦に積んだ。G=B は128×260の両係数候補で解0、G=W は128×759から H mod V の5,646類。M∈Q2(V)なのでW式はBでも共通。
- H を作るために利用できるのはL33850の1積のみ。さらに T を既存1 CCZと無料位相で返すなら T∈Q3(X)+H·Q2(X) が必要。これは H²=H による。5,646類→ X の差を除く5,382類→4次条件で588類。最後に H=(a·b)+c, a,b,c∈X の両超平面で完全判定し**0**。別途D314の全因子先行法では8,191法線中6,375が残り、数百万の直積には進まず上の共通位相から逆算した。

結論はこの読み出し座標・この順の消去契約のみ。独立履歴のほかに新しい高位側情報を保持する場合、E、U、A、実際の回転・後段の観測座標を変える場合、同じ下界とはならない。次はUそのものを固定せず、2つのキャリーと終端のXORが読む領域だけを固定する。

## 再現

低優先度1コア。Python 3.12.16、NumPy 2.3.5、KickMix 1.0.0。下記を check315.py として `OPENBLAS_NUM_THREADS=1 nice -n 17 python -Bu check315.py D193.kmb`。D193は所持する同SHAのものを使用。無作為抽出なし。L番号のHMRは原則0、D311–315の局所射影ではb1985のみ1。結果は固定履歴で矛盾すればその契約では不採用という意味。外側の古典ガードを新設する場合、再評価が必要。公式検証器の代替・Lean証明ではない。

実験スクリプト SHA-256先頭 / CPU秒：307 288f90ca/0.97、308 d261a23a/1.17、309 f00850c9/3.73、310 bd75e97a/1.62、311 22ca51bb/2.72、312 2d12cd4e/10.69、313 1dddab0b/7.86、314 e331741f/8.73、315 1ec3082f/5.91。以下は主要判定をまとめた再現版。未採用の枝数を速度やスコアの改善とはしない。

```python
import hashlib,sys,kickmix as km,numpy as np
from collections import Counter
from itertools import combinations
from functools import reduce
from operator import and_,xor
f=sys.argv[1]
assert hashlib.sha256(open(f,'rb').read()).hexdigest()=='f645cb0c6e62aa292a882d8f3cb516e2b0807096f705940e324e795c88835000'
d=['']+str(km.Circuit.from_file(f)).splitlines()
N=3133452;mask=(1<<N)-1
def iplane(i):
 k=1<<i;u=((1<<k)-1)<<k;k*=2
 while k<N+1:u|=u<<k;k*=2
 return (u>>1)&mask
def unpack(x):return np.unpackbits(np.frombuffer(x.to_bytes((N+7)//8,'little'),dtype='u1'),bitorder='little')[:N]
def word(q,ns):return sum((unpack(q[i]).astype('i4')<<j for j,i in enumerate(ns)),np.zeros(N,dtype='i4'))
def replay(raw=0,end=None,xx=None,lines=d):
 if xx is None:q=[iplane(i)for i in range(22)]+[0]*14; M=mask
 else:q=[sum(((int(x)>>i)&1)<<j for j,x in enumerate(xx))for i in range(22)]+[0]*14;M=(1<<len(xx))-1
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
def matadd(R,z,m):
 while z and z.bit_length() in R:
  t,u=R[z.bit_length()];z^=t;m^=u
 if z:R[z.bit_length()]=z,m;return 0
 return m
def rankker(a):
 R={};K0=[]
 for j,z in enumerate(a):
  v=matadd(R,z,1<<j)
  if v:K0.append(v)
 return R,K0
def solve(R,z):
 m=0
 while z and z.bit_length()in R:
  t,u=R[z.bit_length()];z^=t;m^=u
 return None if z else m
def loc(z):
 while z:b=z&-z;yield b.bit_length()-1;z^=b
def expr(v,a):return reduce(xor,(a[j]for j in loc(v)),0)
def pack(x):return int.from_bytes(np.packbits(np.asarray(x).astype('u1'),bitorder='little').tobytes(),'little')


def dim(A):
 R={};S=[]
 for q in A:
  n=len(R);matadd(R,q,1<<n)
  if len(R)>n:S.append(q)
 return S
def powers(A,k):return dim(A+[reduce(and_,t)for d in range(2,k+1)for t in combinations(A[1:],d)])
def log(label,**kw):print(label,kw)
def rankone(C,x):
 P=powers(C,2)
 N=[v>>len(P)for v in rankker(P+[x&t for t in C])[1]]
 assert len(N)<=22
 masks=[];sold={}
 for i in range(1,1<<len(N)):
  j=expr(i,N);h=expr(j,C);s=solve(rankker([h&u for u in C])[0],x&h)
  if s==None:continue
  masks.append(j);sold[j]=s
  if j^1 in sold:return [j,s^sold[j^1],sold[j^1]],len(N),masks
 return None,len(N),masks
def make(raw=0):
 J={j:q[:]for j,g,p,f,q,b in replay(raw,34555,lines=d) if j in (33716,33724,33735,33753,33851,33975,33824,33998,34005,34015,34223,34258,34517,34552)}
 x=[5,6,10,11,12,20,26,33,35]
 v,ix,inv=np.unique(word(J[33716],x),return_index=True,return_inverse=True)
 assert len(ix)==512
 def pp(f):
  z=unpack(f)
  if np.array_equal(z,z[ix][inv]):return pack(z[ix])
 L={j:[pp(u)for u in q]for j,q in J.items()}
 O=(1<<512)-1
 q=L[33716];M=L[33724][7];U=L[33735][8];C=L[33753][14];A=L[34223][14];B=L[34258][23]
 pi=q[5]^q[12]^q[20]^q[33]
 a=q[5]^q[12];b=q[10]^q[33]
 assert M==((a&b)^q[5]^b) and U==(q[20]^(pi&(M^q[20]))) and C==(q[10]^((q[5]^q[10])&(q[5]^q[33])))
 return O,L,M,U,C,A,B,pi,a,b,ix
def X0(O,q,omit=()):return dim([O]+[v for i,v in enumerate(q)if v and i not in omit])
def sides2(X,Y):
 O=X[0]
 for j in range(1,1<<len(Y)):
  f=expr(j,Y)
  a,T,N=part(X,f,O)
  for i in range(1,1<<len(N)):
   h=expr(i,N);s=expr(h,X)
   if solve(rankker([k&s for k in X])[0],s&f)==None:continue
   r=O^s;A,P,F=part(X,f,r)
   if solve(rankker(P)[0],r&f)==None:continue
   assert solve(rankker(A)[0],r&f)==None
   yield j,h,s,len(A),len(F)

def sieve(X,Y):
 O=X[0];n=len(X);out={};counts=[];R=rankker(X)[0]
 for j,h,s,k,nf in sides2(X,Y):
  q=O^s;f=expr(j,Y);A=[x&q for x in X]
  # The image kernel is one dimension h. Enumerate all possible first factors in the original ambient space.
  V=dim(A);T=powers(V,2)
  N=[i>>len(T)for i in rankker(T+[a&f for a in A])[1]]
  assert N[0]==1 and len(N)==nf+1 and len(V)==n-1
  M=rankker(A)[0];U=rankker(X+Y)[0];sides=0;pred=0;xall=0
  for i in range(2,1<<len(N),2):
   p=expr(i,N);t=expr(p,A)
   if t in (0,q) or solve(rankker([u&t for u in A])[0],t&f)==None:continue
   sides+=1
   W,L=rankker(A+[t&v for v in A]);u=solve(W,f&q)
   if u==None:continue
   pred+=1
   mr=dim([k>>n for k in L])
   assert len(mr)<18
   for idx in range(1<<len(mr)):
    v=((u>>n)^expr(idx,mr))&~1
    if v==0 or v==p:continue
    a,b=sorted([p,v,p^v])[:2]
    H=expr(a,X)&expr(b,X)
    assert H and solve(R,H)==None
    xall+=1
    # Remove affine and output duplication only after exact first-output check.
    out[a,b]=j,h
  counts.append([j,h,sides,pred,xall,len(out)])
  log('side',counts=counts[-1])
 return out
def reduce1(V,x):
 for i,(y,b)in sorted(V.items(),reverse=True):
  if x>>(i-1)&1:x^=y
 return x
def compact():
 S=[5,6,10,11,12,20,26,33,35]
 Q={j:q[:]for j,o,p,f,q,b in replay(0,34019,lines=d)if j in (32012,33286,33384,33418,33724,33735,33753,33761,33762,33824,34015,34018)}
 q=Q[33286];z=word(q,S);qa=word(q,[13,17,28,29]);u,ix,inv=np.unique(16*z+qa,return_index=True,return_inverse=True);s=u%16;v=u//16;tt=(v>>2)&1
 I=[5,11,12,20,26,33,35,8,9,24,25]
 Y=word([q[i]for i in I]+[q[6]^q[10],q[31]^q[16]],range(13))
 L=Y[ix];O=(1<<len(ix))-1;y0=pack(tt)
 def pp(w):
  r=unpack(w);assert np.array_equal(r,r[ix][inv]);return pack(r[ix])
 JWK=[pp(Q[33418][j])for j in (14,23,15)]
 MUC=[pp(Q[j][i])for j,i in zip((33724,33735,33753),(7,8,14))]
 Z=[pp(q[i])for i in I]+[pp(q[6]^q[10]),pp(q[31]^q[16])]
 assert all(Q[j][10]^Q[j][6]==q[10]^q[6]for j in Q)
 return s,v,tt,Y[ix],ix,Z,JWK,MUC, Q,pp
def plane(X,f):
 Z=powers(X,3)
 N=[i>>len(Z)for i in rankker(Z+[a&f for a in X])[1]]
 return N
def setup(s,v,t,y,ix,Z,JWK,MUC,Q,pp):
 T=pack(t);O=(1<<len(ix))-1;M,U,C=MUC;C^=T;S=[O]+Z+[pack((s^(15*t))>>k&1)for k in range(4)]
 L=pp(Q[34015][31]);P=pp(Q[34015][14]);R=pp(Q[34018][30])
 assert R==P&(L^O)^pp(Q[34015][35])
 return S,JWK,[M,U,C,R],T,L
def part(X,f,z):
 a=dim([k&z for k in X]);T=powers(a,2)
 N=[i>>len(T)for i in rankker(T+[k&f for k in a])[1]]
 return a,T,N

def bridge():
 inds=[9,4,8,20,0,3,33,12,19,24,11,2,5,6,10,26]
 t={}
 for i,g,p,f,q,b in replay(0,25613,lines=d):
  if i==24398:t['A']=q[23];t['B']=q[9]
  if i==24586:K=[q[v]for v in inds]
  if i==24672:t['g'],t['e'],t['n'],t['c']=[q[v] for v in (7,23,15,14)]
  if i==24685:t['a']=q[30]
  if i==24725:t['b']=q[30]
  if i==25598:t['x']=q[19];t['y']=q[2];assert not q[9]
  if i==25609:t['s']=q[24];t['d']=q[9]^t['x']&t['y'];assert not q[23]
  if i==25610:t['V']=q[23]
  if i==25613:t['E']=q[23]
 r,ix,inv=np.unique(word(K,range(len(inds))),return_index=True,return_inverse=True)
 def sub(v):
  u=unpack(v);assert np.all(u==u[ix][inv]);return pack(u[ix])
 O=(1<<len(ix))-1;U=[O]+list(map(sub,K))
 a={k:sub(v)for k,v in t.items()};a['D']=a['a']^a['b'];a['R']=a['g']^a['n']
 log('scope',n=len(ix),words=inds,sha=hashlib.sha256((ix+1).astype('<u4').tobytes()).hexdigest())
 return U,a,ix+1

def column_check(S,V,B):
 Z=S+[V];P=powers(S,2);Q=powers(Z,2)
 assert solve(rankker(P)[0],V) is None and solve(rankker(Q)[0],B) is None
 A=powers(S,3);D=powers(Z,3)
 U=[v>>len(A)for v in rankker(A+[V&x for x in S])[1]]
 L=[v>>len(D)for v in rankker(D+[B&x for x in S])[1]]
 N=[expr(v&((1<<len(U))-1),U)for v in rankker(U+L)[1]]
 log('degree',S=len(S),powers=[len(P),len(Q),len(A),len(D)],V=U,B=L,common=N)
 if len(N)>16:return
 assert N[0]==1
 good=[]
 for i in range(2,1<<len(N),2):
  p=expr(i,N);x=expr(p,S)
  if not all(solve(rankker([e&z for e in Y])[0],f&z)!=None for z in (x,x^S[0])for Y,f in ((P,V),(Q,B))):continue
  good.append(p)
 ans=[];n=0
 W=set(good)
 for p in good:
  for q in good:
   if p>=q or q>p^q or p^q not in W:continue
   n+=1;H=expr(p,S)&expr(q,S)
   if solve(rankker(P+[e&H for e in S])[0],V)==None:continue
   if solve(rankker(Q+[e&H for e in Z])[0],B)==None:continue
   ans.append([p,q])
 log('cubic',normal=len(good),n=n,passnum=len(ans),hits=ans[:6])

def restriction(H,f,U):
 T=powers(H,2);R=rankker(T)[0]
 J=plane(H,f)
 cols=[]
 for i in range(2,1<<len(J),2):
  z=expr(i,J);u=expr(z,H)
  p=[reduce1(R,u&v) for v in U];t=reduce1(R,f)
  if solve(rankker(p)[0],t)!=None:cols.append((z,p,t))
 return cols

def compare():
 K,t,ix=bridge()
 column_check(dim(K+[t[i]for i in ('g','e','n','c','a','b')]),t["V"],t["B"])
 s,v,t,y,ix,Z,JWK,MUC,Q,pp=cs=compact()
 for m in range(8,16):print(m,len(np.unique((s^(m*t))|(y<<4))))
 S,jwk,Y,T,L=setup(*cs)
 X=S+jwk;O=X[0];M,U,C,R=Y
 o=sieve(X,Y)
 for a,b in o:
  H=expr(a,X)&expr(b,X);V=X+[H,M^C];Z=powers(V,2)
  assert not rankker(Z+[U,R])[1]
  assert not part(V,R,O)[2] and not part(V,U^R,O)[2]
  N=part(V,U,O)[2]
  for i in range(1,1<<len(N)):
   h=expr(i,N);s=expr(h,V);r=O^s
   if solve(rankker([k&s for k in V])[0],U&s)!=None:
    assert solve(rankker(powers(dim([k&r for k in V]),2))[0],U&r)==None
 print('D310',len(o))
 O,L,M,U,C,A,B,pi,a,b,ix=make(1<<1985)
 E=L[33975][9];T=L[33824][25];Y=X0(O,L[34258],(23,7,30));W=B^M
 X=X0(O,L[33716]);D=dim(X+[M^C]);Z=dim(Y+D+[U])[len(Y):]
 p0=powers(dim([i&pi for i in Y+[M]]),2)
 print('D311',len(p0),len(dim(p0+[pi&B])))
 o=sieve(D,[U]);RR=rankker(Y)[0];V=rankker(powers(Y,2))[0]
 hs={reduce1(RR,expr(a,D)&expr(b,D)^expr(j,Z)) for a,b in [(0,0)]+list(o)for j in range(1<<len(Z))}
 ok=[h for h in hs if solve(V,h)!=None]
 print(len(o),len(hs),len(ok))
 assert not any(solve(rankker(powers(dim(Y+[h]),2))[0],W)!=None for h in ok)
 X=dim(X0(O,L[33824],(25,))+[E]);V=dim(Y+[E]);P=powers(V,2)
 T0=[reduce1(rankker(V)[0],i)for i in P[len(V):]]
 assert solve(rankker(powers(V+[M],3))[0],A)==None
 for G in [W,B]:
  iv=set()
  P1,P2=restriction(V,W,T0),restriction(V+[G],A,T0)
  for m,p,x in P1:
   for n,q,y in P2:
    R,K=rankker([i^(j<<512)for i,j in zip(p,q)]);u=solve(R,x^(y<<512))
    if u!=None:
     iv.update(u^expr(j,K) for j in range(1<<len(K)))
  X2=powers(X,2);X3=powers(X,3);Q3=rankker(X3)[0];Q1=rankker(X)[0];r=reduce1(Q3,T)
  J=[[reduce1(Q3,v&t)for t in X2[len(X):]] for v in T0];R={}
  for h in iv:
   H=expr(h,T0);K=reduce1(Q1,H)
   if K not in R:
    z=[expr(h,p)for p in zip(*J)]
    R[K]=solve(rankker(z)[0],r)!=None
  ok=[k for k in R if R[k]]
  print('W' if G==W else 'B',len(iv),len(R),len(ok))
  assert all(rankone(X,h)[0]==None for h in ok)
compare()
```
