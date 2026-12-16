# 逆平方根36Q D717–723：三つのTを別々の時刻に置くときの中央断面

2026-12-17 JST。[認定親D553](https://github.com/corcondor/gvqcc/blob/b217c5a57d24f1f1bc5c47665d91b591e479ce0d/research/invsqrt-astra-notes/2026-12-17-e039347e-d529-d553-two-time-mixed-phase-ja.md) SHA-256 `e039347e769dfa4c62363bdcce1056e31cf54bc0c599e8f4a7d79dedf48c81cb`、36Q・一般角33・期待T6。**採用差0。期待実行1,391.34375 paid、期待費用58,632.643456のまま。** 目標1,390未満。今回の三重直書き＋追加3Tは、後段の全時刻まで広げても不採用。新しいKMB作成・公式再走・提出なし。親バイナリは載せない。

## 1　既出と変更点

[旧D73](https://github.com/corcondor/gvqcc/blob/84ffc67ae9b00e22744dcf8a477ea0c6a75d205a/research/invsqrt-astra-notes/2026-12-16-bd33a6d3-d73-direct-write-signed-cycles-ja.md) の3直書き、[D152–153](https://github.com/corcondor/gvqcc/blob/84ffc67ae9b00e22744dcf8a477ea0c6a75d205a/research/invsqrt-astra-notes/2026-12-16-f5c0dfdb-d149-d153-conditional-terminal-closure-ja.md) の同時刻補正を出発点にした。D717–719は近傍での照合であり、新規成果に数えない。[D25](https://github.com/corcondor/gvqcc/blob/84ffc67ae9b00e22744dcf8a477ea0c6a75d205a/research/invsqrt-astra-notes/2026-12-16-bd33a6d3-d25-d26-three-t-sign-ja.md)のS繰上げ・[D143–145](https://github.com/corcondor/gvqcc/blob/84ffc67ae9b00e22744dcf8a477ea0c6a75d205a/research/invsqrt-astra-notes/2026-12-16-f5c0dfdb-d143-d145-separated-t-placements-ja.md) の別時刻配置を使うが、1本・2本のXORや三角形の辞書に制限せず、**3時刻とも任意のアフィン式、最終命令まで**を対象にする。データ軌道を固定した測定位相の必要条件で、全体最適性の証明ではない。

[KickMix §II.1 (1)・§III.1.3](https://arxiv.org/html/2610.23832v2#S2.SS1) の測定ごとの符号と実行費用、[Amy–Mosca §3 Example 3.1](https://arxiv.org/pdf/1601.07363#page=5) のmod 8位相多項式を使用。[算術テンソル幾何学 §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6108-L6145) からは値の配置点と最終使用を区別する発想。下記の中央断面は実際のブール評価線形空間の交差で、論文の幾何価格をpaid換算したものではない。

## 2　実命令・残差

Lは宣言含むKMX表示1始まり、半開区間。b2147=1, b346=b338=0 の時だけ親の左区間を右の実命令にする。各古典結果は L21405,7731,7582 のHMRで既知、変数 m は順に b2147, b5993=b346⊕b2147, b5992=b338⊕b2147 で全て1。以下 + はGF(2)（整数位相の式を除く）。

|区間|置換前→そのまま残す区間|u,y,z|書込み|
|---|---|---|---|
|S0|[21486,21537)→[21519,21535)|q7,q27,1|L21522 CCX q27 q26 q23|
|S1|[22194,22297)→[22266,22296)|q15,q1,q27|L22269 CCX q1 q26 q23|
|S2|[22865,22945)→[22923,22944)|q14,q18,q1|L22926 CCX q18 q26 q23|

入口 x=q23, a=y+u, b=q26+u（S1,2はq26+y）。x′=x+u+ab。前のCZ(x,u)、後のCZ(x′,z)（z=1ならZ）を除いた旧直書きの要清算符号は eᵢ=xab。3個のXORを直す。3個同時なら、上記の古典条件下で1.5 paid削減**前払い分**。3Tで済めば期待値は減少1.5/8 paid、費用減少 (36×1.5−9×3)/8=3.375。しかしその条件は満たせない。

測定生ビットをb2147だけ1、他0に固定。x=1…16,384と残りからseed 1410828で復元なし32,768件を選択。第1,2,3符号の1は6,896、6,095、6,245件。全履歴で等価ならこの必要条件も通るはず。この固定履歴・部分集合で矛盾があれば十分で、逆向きは主張しない。コードのZダミーは元PCを保つ観測用で、物理パッチではない。

## 3　中央断面の退避方向

Vⱼを同時に使える36線と1の張り、LをL21406〜45078全時刻のVⱼの和とする。X・CX・SWAPでVⱼは変わらず、HMRは固定履歴で0へのリセットなので縮小だけ。従って最初と各発火CCX/CSWAP直後にだけ観測する。この間のどの時刻も、後から消えた方向を余分に残した直前断面で覆える。

三つのTを時刻 i ≤ j ≤ k でアフィン式 f,g,h に掛け、他はS,Z,CZと可逆アフィン配線だけで符号へ戻す。既存ゲートや測定順は変えない。符号単位はπ/4の4倍だから mod 2 で f+g+h=0 が必要（定数は補数で吸収、T†は無料Sの違い）。ゆえに

```
Pⱼ = Σ_{a≤j} Vₐ,  Fⱼ = Σ_{a≥j} Vₐ,  Xⱼ = Pⱼ ∩ Fⱼ
g ∈ Vⱼ,  f = g+h ∈ Xⱼ,  h = f+g ∈ Xⱼ.
```

**Xⱼ=Vⱼなら時刻を分ける利得はこのモデルではない。** さらに整数で f+g−(f XOR g)=2fg。Sでmod 4を消すため z=fg は Jⱼ=L∩span(Xⱼ·Vⱼ) に入る。これは異なる時刻を掛けるゲートではなく、既に別々に払った三つのTの整数恒等式である。

Lの生成列E上で z=ΣcᵢEᵢ、δ(c)=Σ_{i<j} cᵢcⱼEᵢEⱼ とすると、整数の 2ΣcᵢEᵢ−2z=4δ(c) mod 8。無料空間Qには実時刻ごとの1,Z,CZと、Eの零関係のδを含める。係数表示差はQで消える。δの偏極は2関数の積と重複E項。よってJⱼ/Vⱼの基底をtₐとすれば、次が必要。

```
e₀+e₁+e₂ ∈ Q + span{δ(tₐ), tₐ·v (v∈Vⱼ), tₐ·t_b (a<b)}
```

右辺の追加列を個別の無料命令と扱わない。Jの計算時はLの全ピボット座標に末尾2,048座標を加えた射影に圧縮した。L上では単射であることを検査。積空間とLの交差は緩和で増えてもよい。上の最終消去は49,152点へ戻す。

## 4　原票

Lの実生成値500、階数475。実時点の1,Z,CZ 15,025列、零関係の繰上げ25列、合計階数13,188。3残差の非空7結合は全てQに入らない。各マスクはS0を下位に置く。

* D722 全475断面で Xⱼ=Vⱼ とした同時刻校正。非自明な追加列がある462断面・44,629列、3,234判定中6陽性。マスク1はL21474/21523、2はL22175/22270、4はL22848/22927。マスク3,5,6,7は0。陽性は必要条件の通過であって実装成功ではない。
* D723 Xⱼ/Vⱼが0の399断面はD722に帰着し再走不要。残る76断面（L24400〜32946に分布、余剰1〜18次元）に13,118列を加え、532判定、通過0。これで3Tのどの時刻配置も、固定した3直書きのマスク7を直せない。時間が約16%になったとは言えない。399/475を重い再判定から落とせたという**断面数の比較**。
* 追加4本以上のT、新規CCX、他の履歴対応、配置前の算術の変更は別。次はL21405の測定を動かすため、直書き時のq7への書込みそのものを変える。

## 5　再現

Python3.12.16 / NumPy2.3.5 / kickmix1.0.0 / g++14.2。親は `strict_d553.kmb`。下のコードをUTF-8、LF、末尾改行1個で保存する（ターミナル標準入力と同じ内容）。`g++ -std=c++17 -O3 -march=native strict_d25b.cpp -o d25b`、`OPENBLAS_NUM_THREADS=1 nice -n17 python -Bu strict_d723.py`。子プロセスは同一入力をローカルでGF(2)消去するだけ。実行したC++ソースSHA-256 `ff0d4955d3fd5dcaa0948f954bb29ee3dd54c83f027a05352cb930023496250e`、実行ファイル `dfa53ba26cf6130b1dd4d9cd0b6ab388a3ccfbe2b7b447ff7e5d72a9b03dfa5b`（再ビルド時は環境差あり）。

|入力|PythonソースSHA-256|壁秒/CPU秒 Python+子（各1回）|
|---|---|---|
|D722|`41c0c8467bc9299e43e8a9d3ebe27d23119c93ac10d07b5e10faf65a69479254`|56.318 / 21.502+35.330|
|D723|`a54d4f9604cbcd6fba0ad3ecc4d151f48230afb78da734940c34315ac4dbb2c5`|21.578 / 7.453+14.299|

D722の動作再現は下のD723の `Yv=...` からループ内の `I=intersect(U,X)` までを下記に置き換え、最終の `print("nontriv",...);` の部分だけを外す。元のD722実行版では引数Xと、A2のうちXを含む加算項自体を外していた。以下は同一計算・別表記。

```python
for j,U in Xv:
 if j in indices: continue
 I=intersect(U,[])
```

### strict_d723.py

```python
import numpy as np, kickmix as km, hashlib
from itertools import combinations
from operator import xor
from functools import reduce
from pathlib import Path
N=49152
f='strict_d553.kmb'
assert hashlib.sha256(Path(f).read_bytes()).hexdigest()=='e039347e769dfa4c62363bdcce1056e31cf54bc0c599e8f4a7d79dedf48c81cb'
d=['']+str(km.Circuit.from_file(f)).splitlines()
def replay(raw=0,end=None,xx=None,lines=d):
 M=(1<<N)-1
 xx=np.r_[np.arange(1,16385,dtype="u4"),np.random.default_rng(1410828).choice(3133452-16384,32768,replace=False)+16385].astype("u4")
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

spec=[(21486,21537,21519,21535,7,27),(22194,22297,22266,22296,15,1),(22865,22945,22923,22944,14,18)]
raw=1<<2147
z=d[:]
for l,r,a,b,u,y in spec:
 z[l:r]=["Z q0"]*(a-l)+d[a:b]+["Z q0"]*(r-b)
guard=[i[0]for i in spec]
wires=list(range(36));targets=[];l0=21406
qvals={};prods={};Xv=[]
def addcur(j,q,k=None):
 R=[mask]+q;Xv.append((j,list(R)))
 for i in (range(37) if k==None else [k+1]):
  x=R[i]
  if x and x not in qvals:qvals[x]=(j,i-1)
  if x:
   for p,y in enumerate(R):
    xy=x&y
    if xy and xy not in prods:prods[xy]=(j,i-1,p-1)
prev=[]
for j,op,p,g,q,b in replay(raw,45078,lines=z):
 if j in guard:
  k=guard.index(j);l,r,a,e,u,y=spec[k]
  assert b[[2147,5993,5992][k]]
  targets.append(q[23]&(q[u]^q[y])&(q[26]^q[u if not k else y]))
 if j<l0:continue
 if j==l0:addcur(j,q)
 for x in prev:addcur(j,q,x)
 prev=[]
 if g and op in ('CCX','CSWAP'):prev=p[-1:] if op=='CCX'else p[-2:]
Q0=list(prods);V=list(qvals)
B,K=rankker(V);extra=[]
for m in K:
 a=r=0
 for i in loc(m):
  r^=a&V[i];a^=V[i]
 assert not a
 if r:extra.append(r)
print('atoms',len(Xv),len(V),len(B),len(prods),len(extra),[x.bit_count()for x in targets])
Q0+=extra
import subprocess,struct
def cksel(Q0,ps=[],indices={},targets=targets):
 data=list(expr(i,targets)for i in range(1,1<<len(targets)))
 M=len(Q0)
 a=[N,M,len(ps),len(data),len(indices)]+[1]*M+[v for i in range(1,len(data)+1)for v in (i,1)]
 for j,inds in indices.items():a+=[j,len(inds)]+inds
 P=subprocess.Popen(["./d25b"],stdin=subprocess.PIPE,stdout=subprocess.PIPE)
 P.stdin.write(struct.pack("<%dI"%len(a),*a))
 for v in Q0+ps+data:P.stdin.write(v.to_bytes(N//8,"little"))
 P.stdin.close()
 out=P.stdout.read();assert P.wait()==0
 print(out[:550],len(out))
 print("time",time.monotonic()-start,time.process_time()-start_cpu)
from collections import Counter
W=2048
Ipre=np.array([i-1 for i in B]);
def compress(v):return ((v>>(N-W))<<len(B))|pack(unpack(v)[Ipre])
LV=list(map(compress,V));RL,K1=rankker(LV);assert len(RL)==len(B)
def lift(c):
 r=p=0
 for i in loc(c):
  r^=p&V[i];p^=V[i]
 return r
def intersect(U,X):
 A=[compress(a)for a in U if a]
 AN=[a for a,b in rankker(A)[0].values()]
 A2=[a&b for a,b in combinations(AN,2)]+[a&compress(y) for y in X for a in AN]
 C=rankker(A+A2+LV)[1]
 L=len(A)+len(A2)
 D=[c>>L for c in C if c>>L]
 er=rankker(D)[0];ik=sorted(er)
 for i,j in enumerate(ik):
  for k in ik[i+1:]:
   if (er[k][0]>>(j-1))&1:er[k]=(er[k][0]^er[j][0],0)
 D=sorted([v for v,k in er.values()],key=int.bit_count)
 ba=rankker(A+[expr(m,LV)for m in D])[0]
 out=[]
 for j,(v,c)in enumerate(ba.values()):
  if j>=len(AN):
   m=D[(c.bit_length()-1)-len(A)]
   out.append((expr(m,V),lift(m)))
 return out
ps={};indices={};config=Counter()
Yv=[(j,[solve(B,u)for u in U])for j,U in Xv]
def getscan(G):
 R={};ret=[]
 for j,U in G:
  for x in U:
   while x:
    b=x.bit_length()
    if b in R:x^=R[b]
    else:R[b]=x;break
  ret.append(list(R.values()))
 return ret
pa=getscan(Yv);fu=getscan(Yv[::-1])[::-1];trace={}
for m,((j,U),(_,C),P,F)in enumerate(zip(Xv,Yv,pa,fu)):
 if len(P)+len(F)-len(B)==len(rankker(C)[0]):continue
 D=[expr(k>>len(P),F)for k in rankker(P+F)[1]]
 M=[v for v,i in rankker(C+D)[0].values()][len(rankker(C)[0]):]
 X=[expr(v,V)for v in M]
 trace[j]=len(X)
 I=intersect(U,X)
 config[len(I)]+=1
 candidates=[r for t,r in I]+[t&u for t,r in I for u in U]+[t&u for (t,r),(u,s)in combinations(I,2)]
 inds=list(set(ps.setdefault(t,len(ps))for t in candidates if t and t not in prods))
 if inds:indices[j]=inds
 if sum(config.values())%100==0:print("progress",j,config,len(ps),time.monotonic()-start)
print("nontriv",len(trace),min(trace),max(trace),Counter(trace.values()));print("pre",len(ps),len(indices),config,time.monotonic()-start,time.process_time()-start_cpu)
if len(ps)<212000:cksel(Q0,list(ps),indices)
```

### strict_d25b.cpp

```cpp
#include<bits/stdc++.h>
#include<unistd.h>
using namespace std;
using U=uint64_t;
using V=uint32_t;
constexpr int BS=8;
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 auto t=chrono::steady_clock::now();
 auto elapsed=[&](){return chrono::duration<double>(chrono::steady_clock::now()-t).count();};
 auto get32=[](){unsigned x;cin.read((char*)&x,4);assert(cin.good());return int(x);};
 int n=get32(),M=get32(),P=get32(),T=get32(),K=get32(),W=n/64,L=M+P+T;
 assert(n%512==0&&L<260000&&n<65536);
 vector<int> al(M),ttl(T),qtime(T),anchor(K);vector<vector<int>>gs(K);
 for(auto&x:al)x=get32();
 for(int i=0;i<T;i++)ttl[i]=get32(),qtime[i]=get32();
 for(int k=0;k<K;k++){
   anchor[k]=get32();gs[k].resize(get32());for(auto&i:gs[k]){i=get32();assert(i<P);}
 }
 cerr<<"pid="<<getpid()<<" n="<<n<<" active="<<M<<" probes="<<P<<" targets="<<T<<" anchors="<<K<<" MiB="<<L*(W*8.)/1048576<<endl;
 U*r=(U*)aligned_alloc(64,8ULL*W*(L+256));assert(r);
 auto row=[&](int i){return r+1LL*i*W;};
 for(int i=0;i<L;i++){cin.read((char*)row(i),W*8);assert(cin.good());}
 U*tab=row(L);memset(tab,0,W*8);
 auto xr=[&](U*__restrict dst,const U*__restrict src){
  for(int k=0;k<W;k++)dst[k]^=src[k];
 };
 int pos=0,rank=0,times=0;unsigned long long cnt=0;vector<int> born(n,-1);
 while(pos<M){
  U*p[BS];int iw[BS];U bm[BS];int s=0,start=al[pos];
  for(;s<BS&&pos<M&&al[pos]==start;){
   U*a=row(pos++);
   for(int j=0;j<s;j++)if(a[iw[j]]&bm[j])xr(a,p[j]);
   int b=W-1;while(b>=0&&!a[b])b--;if(b<0)continue;
   p[s]=a;iw[s]=b;int q=63-__builtin_clzll(a[b]);bm[s]=U(1)<<q;
   assert(born[b*64+q]==-1);born[b*64+q]=start;
   for(int j=0;j<s;j++)if(p[j][b]&bm[s])xr(p[j],a);
   s++;rank++;
  }
  if(s==0)continue;
  for(int j=0;j<s;j++)for(int i=0;i<(1<<j);i++){
   U*__restrict dst=tab+(i+(1<<j))*W;
   U*__restrict aa=tab+i*W;U*__restrict b=p[j];
   for(int k=0;k<W;k++)dst[k]=aa[k]^b[k];
  }
  for(int i=pos;i<L;i++){
   if(i==M)for(int b=1;b<(1<<s);b++)for(int j=0;j<s;j++)if(b>>j&1)tab[1LL*b*W+iw[j]]^=bm[j];
   U*a=row(i);int index=0;
   for(int j=0;j<s;j++)index|=(!!(a[iw[j]]&bm[j]))<<j;
   if(index){cnt++;xr(a,tab+1LL*index*W);}
  }
  if(rank/2048>times){times=rank/2048;cerr<<"rank "<<rank<<" pos "<<pos<<" elapsed "<<elapsed()<<endl;}
 }
 assert(pos==M);
 cerr<<"global rank="<<rank<<" rowops="<<cnt<<" wall="<<elapsed()<<endl;
 vector<int> perm(n),order(n);iota(order.begin(),order.end(),0);
 sort(order.begin(),order.end(),[&](int i,int j){return born[i]!=born[j]?born[i]>born[j]:i>j;});
 for(int i=0;i<n;i++)perm[order[i]]=i;
 vector<U> tmp(W);
 for(int i=M;i<L;i++){
  auto*a=row(i);fill(tmp.begin(),tmp.end(),0);
  for(int j=0;j<W;j++)for(U g=a[j];g;g&=g-1){int x=perm[64*j+__builtin_ctzll(g)];tmp[x>>6]|=U(1)<<(x&63);}
  memcpy(a,tmp.data(),8*W);
 }
 cerr<<"permuted t="<<elapsed()<<endl;
 vector<U*>rr(n);vector<int>piv;
 auto reduce=[&](U*a){
  int j=W-1;
  while(j>=0){
   if(!a[j]){j--;continue;}
   int p=64*j+63-__builtin_clzll(a[j]);
   if(!rr[p])return p;
   U*b=rr[p];for(int i=0;i<=j;i++)a[i]^=b[i];cnt++;
  }return -1;
 };
 size_t amax=0;for(auto&g:gs)amax=max(amax,g.size());
 U*work=(U*)aligned_alloc(64,8ULL*W*(amax+2));assert(work);
 auto top=[&](U*a){for(int i=W-1;i>=0;i--)if(a[i])return 64*i+63-__builtin_clzll(a[i]);return -1;};
 vector<int> easy(T),hits(T);
 for(int i=0;i<T;i++){int p=top(row(M+P+i));easy[i]=p<0||born[order[p]]>=qtime[i];if(easy[i])cout<<"free "<<ttl[i]<<endl;}
 long long tests=0,ok=0;
 for(int k=0;k<K;k++){
  for(int h:piv)rr[h]=nullptr;piv.clear();
  for(int a:gs[k]){
   U*x=work+1LL*piv.size()*W;memcpy(x,row(M+a),8*W);
   int h=reduce(x);if(h<0)continue;rr[h]=x;piv.push_back(h);
  }
  for(int i=0;i<T;i++)if(qtime[i]<=anchor[k]&&!easy[i]){
   U*x=work+1LL*piv.size()*W;memcpy(x,row(M+P+i),8*W);tests++;
   int h=reduce(x);if(h<0||born[order[h]]>=qtime[i]){hits[i]++;ok++;cout<<"keep "<<ttl[i]<<" "<<anchor[k]<<" "<<piv.size()<<"\n";}
  }
  if((k+1)%250==0)cerr<<"anchor "<<k+1<<" hits="<<ok<<" time="<<elapsed()<<endl;
 }
 for(int i=0;i<T;i++)if(hits[i])cout<<"total "<<ttl[i]<<" "<<hits[i]<<"\n";
 cerr<<"anchors done tests="<<tests<<" positive="<<ok<<" eliminations="<<cnt<<" wall="<<elapsed()<<" cpu="<<double(clock())/CLOCKS_PER_SEC<<endl;
 free(work);free(r);
}
```
