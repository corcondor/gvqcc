# D184–186　平方根2桁の全8区間：高次出力と低位2ビットを分離する

[認定親 D127b](https://github.com/corcondor/gvqcc/commit/ed6f4b198e284cbd68d5634d3c46f615708f4072)、SHA-256 `f5c0dfdba2438f2251b896e266e176490f76b62f25c4d4536ec5edfa52b69c2b`。**入口とデータ出口を固定するなら、先頭9行のどの隣接2行も積数を減らせない。** 36Q・一般角33・期待実行 paid 1,391.84375・期待費用58,650.643456は据え置き。窓は重なるので下界を足せない。3行以上をまとめたり異なる出力を後で読む方式には適用しない。実KMBの更新・公式再実行・提出なし。

## 旧モデルとの差

[D88](https://github.com/corcondor/gvqcc/blob/7182226d42a80c0675e421e6a3673930a645caa8/research/invsqrt-astra-notes/2026-12-16-bd33a6d3-d88-root-thermometer-quotient-ja.md) は L1201–1425 で3つの比較結果を物理的に作る場合に限り13積必要、根の2ビットと余りだけなら12積まで下界が下がった。ここでは **比較結果を1個も仮定せず**、低位2ビットが余りでどう読まれるかを使って13に締める。D19iとD127bの先頭1874命令は一致。宣言込み1始まり、表の上端を含まない。

[Muñoz-Coreas・Thapliyal Algorithm 1, lines 7–19](https://arxiv.org/pdf/1712.08254#page=5) の非復元型算術は根と符号付き残余を次段へ渡す。以下は原論文の分解を仮定せず、実命令の入出力で検査。[Soeken §II (4)](https://arxiv.org/pdf/2005.01778#page=2) と同じ、既存の値の任意アフィン結合どうしのANDを1積に数える。CSWAPのデータ部分も1積を2線にXORすればよい。[Khattarほか §II.1 (1)](https://arxiv.org/html/2610.23832v2) のHMRは生の測定結果を固定したときデータをゼロにし、位相に符号を出す。必要条件なので位相・幅・測定順の制約は緩め、全中間値を好きなだけ残してよい。[ATGのアーベル符号の切断公式](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6833-L6843) は非線形な到達集合をそのまま扱えない。以下の商階数は幾何学価格のpaid換算ではない。

## 反証用の実入力

k=1,…,8 について x=i·2^(16−2k)、2^(2k+2)≤i<2^(2k+4)。低4ビットを u=(u₀,u₁,u₂,u₃)、残りの入口線を B と呼ぶ。Bの異なる値に対して16通りのuが全部実在する。表の番号は q の添字。P は出口の1本、F は出口の P と、入口でu₃だった番号の線とのXOR。両方とも出口からただで読める。

|k|区間|u の4本|P|実入力数|親の積数＝必要数|
|---:|---|---|---:|---:|---:|
|1|[953,1030)|16,34,18,15|1|48|5|
|2|[976,1112)|8,35,16,34|14|192|7|
|3|[1030,1201)|12,20,8,35|15|768|9|
|4|[1112,1303)|10,33,12,20|18|3,072|11|
|5|[1201,1426)|6,5,10,33|34|12,288|13|
|6|[1303,1561)|2,11,6,5|16|49,152|15|
|7|[1426,1717)|4,19,2,11|35|196,608|17|
|8|[1561,1874)|0,3,4,19|8|786,432|19|

D185の第5組の実CCXは L1218,1224,1233,1243,1251,1257,1322,1331,1339,1348,1360,1369,1374。P=q34 はu₀,u₁によらず、F=q33+q34 は旧座標で F(B,0)+u₃+u₂+(1+u₂)(u₀ OR u₁)。+はXOR。例えば x=262144,262208,262272,262336 に対し F=1,0,0,0、x=262400から64刻みの次の4点では F=0,0,0,0。これは両組の相違に必要な例で、次数の計算は表の実入力全部を使う。

## 2積を消去できてしまう矛盾

R_j は入口の j 次以下の値の線形包、Y は全データ出口の線形包。d=k+4 と置く。各組で、次を実測した。

1. h=dim(R_{d−1}+Y)−dim R_{d−1}=k。Pの最小次数 k+2、Fの最小次数3。
2. P は u₀,u₁ のどちらにも依存しない。B と u₃=0 を最初のブロックに固定すると、F は u₂=0 で00だけ他の3点と異なり、u₂=1 で4点同値。第7組は0と1が反転するが性質は同じ。

t個のANDからできる関数の次数は t+1 以下。最後に使用する積から逆順に2因子を代入し、ブール関係 x²=x により1回で単項式の次数は高々1増えるため。

仮に 2k+2 積で実現したとする。最初の k+2=d−2 積は全て R_{d−1} に属する。残りの k 積は h=k 方向を担うため、R_{d−1} を除いた商で独立。この k 積を係数1で使う線形結合は R_{d−1} 内にない。従って **PとFはどちらも最初の k+2 積だけで作れるはず**。

ここで最初の k+2 積のうち、初めて u₀ または u₁ を読むANDを取る。その入力因子の一つは ℓ(u₀,u₁)+g(B,u₂,u₃)、ℓは非零線形、gはそれ以前に計算済み。因子が定数 c になるよう片方の変数を解いて他方 t と既知値のXORに置く。そのANDは無料になった。c は上の u₂=0 の例で00を含むように取れる。残る直線は00と他の1点を含み、Fのt方向差分は1。u₂=1ではどの直線でも0。従ってFへのtの影響は定数でなく、tを読むANDが少なくとももう一つある。再び最初のものの因子を固定して t も解き、さらに1積を除ける。

二度とも低位2ビットだけを制約した。Pはそれらに依存しない。B,u₂,u₃ の全組で同じ P を k 積で計算できたことになり、次数 k+2 と矛盾。よって必要積数は 2k+3 以上で親が達成。この主張は既知のゲート消去と次数・商階数の本回路への適用であり、手法の学術的初出の主張ではない。

D184では第5組に対し9〜13次の先頭項に共通し得る線形因子を求めたが、各次数dで d+1 次元が残り、対応する d 個の積の張る空間にも先頭項が入った。この緩和を拡大せず、低位の読み方に切り替えた。

## 再現

Linux、Python 3.12.16 / NumPy 2.3.5 / KickMix 1.0.0。乱数なし、1コア低優先度、全て完了。実験環境では `PYTHONPATH=vendor OPENBLAS_NUM_THREADS=1 nice -n 17 python -Bu strict_d186.py`（D184、185も番号以外同様）。原票D186 SHA-256 `8549d8394f0d7d11f51c3e95e47ccd5350a1ee70c3c495275dcaefe4078cceb9`。下表は実験ソースで、後掲の独立版とは異なる。

|D|SHA-256|wall/CPU秒|
|---|---|---:|
|184|1452b1a4ab32cfae40a12643fdeb649434665c21717b7dd7b4c29f61097a136f|0.187/0.186|
|185|2420b926a4a9b6be75eaf9a231b185a529d223e3a9f54e61044b7d608b68228c|0.116/0.115|
|186|7e337a76aea1487326ae2bde36161f074c008966440f345a559938f1aa95779d|1.277/1.276|

**独立再生版**。次を `check.py` として保存し `python check.py parent.kmb`。測定条件の有無で変わらないデータ部分を検査し、各入口の実在しないBを未知値として消去する。具体的には次数降順にメビウス変換後の係数を行にし、未知値の部分を掃き出し、残った36ビットの式を次数別に保持。u は全16点あるので、uの次数を足してから出口上の階数を数える。実行して8組一致を確認。親回路自体は非掲載。

```python
import hashlib,sys,numpy as np,kickmix
path=sys.argv[1]
assert hashlib.sha256(open(path,"rb").read()).hexdigest()=="f5c0dfdba2438f2251b896e266e176490f76b62f25c4d4536ec5edfa52b69c2b"
d=['']+str(kickmix.Circuit.from_file(path)).splitlines()
seams=[953,976,1030,1112,1201,1303,1426,1561,1717,1874]
N=1<<20
M=(1<<N)-1
def plane(i):
 t=1<<i
 if i>=20:return 0
 v=((1<<t)-1)<<t;t*=2
 while t<N:v|=v<<t;t*=2
 return v
def unpack(a):
 return np.unpackbits(np.frombuffer(a.to_bytes(N//8,'little'),'u1'),bitorder='little')[1:]
q=[plane(i)for i in range(22)]+[0]*14
U={};old=None
for j,l in enumerate(d[1:1875],1):
 if j in seams: U[j]=tuple(q)
 if j==1874:break
 a=l.split();op=a[0]
 if op=="PUSH_CONDITION":assert old is None;old=q.copy();continue
 if op=="POP_CONDITION":assert q==old;old=None;continue
 if op in ("Z","Z_POW","CZ","APPEND_TO_REGISTER","REGISTER"):continue
 assert 'if'not in a
 u=[int(s[1:])for s in a if s.startswith('q')]
 if op=="X":q[u[0]]^=M
 elif op=="CX":q[u[1]]^=q[u[0]]
 elif op=="CCX":q[u[2]]^=q[u[0]]&q[u[1]]
 elif op=="CSWAP":
  a,b,c=u;v=q[a]&(q[b]^q[c]);q[b]^=v;q[c]^=v
 elif op=="HMR":assert old is None;q[u[0]]=0
 else:raise ValueError(l)
assert old is None
def matadd(T,a,_):
 while a and a.bit_length()in T:a^=T[a.bit_length()][0]
 if a:T[a.bit_length()]=(a,0)
def log(action,**kw):print(action,kw)
def packed(a):return int.from_bytes(np.packbits(a,bitorder='little'),'little')
def one(k):
 lo,hi=seams[k-1],seams[k+1];n=2*k;shift=16-n
 ids=(np.arange(1<<(n+2),1<<(n+4),dtype=np.uint32)<<shift)-1
 nc=len(ids)//16
 X=np.array([unpack(a)[ids].reshape(nc,16) for a in U[lo]],dtype=np.uint8)
 qY=np.array([unpack(a)[ids].reshape(nc,16) for a in U[hi]],dtype=np.uint8)
 u=[next(j for j,v in enumerate(X)if np.all(v==((np.arange(16)>>i)&1)))for i in range(4)]
 others=[j for j in range(36)if j not in u]
 assert np.all(X[others]==X[others,:,:1])
 b=[j for j in others if np.any(X[j]) and not np.all(X[j])]
 assert len(b)==n
 codes=np.sum(X[b,:,0].T*(1<<np.arange(n)),axis=1,dtype=np.int64)
 assert len(np.unique(codes))==nc
 N=1<<n
 miss=np.setdiff1d(np.arange(N),codes)
 assert len(miss)==N//4
 val=np.zeros((N,16),dtype=np.uint64)
 val[codes]=np.sum(qY.astype(np.uint64)*(1<<np.arange(36,dtype=np.uint64))[:,None,None],axis=0,dtype=np.uint64)
 # Transform on the known (zero-extended) data, all 36 outputs in parallel.
 w=val.reshape(-1)
 for p in range(n+4):
  ww=w.reshape(-1,2,1<<p);ww[:,1]^=ww[:,0]
 msk=(1<<36)-1
 z=[int.from_bytes(v.tobytes(),'little')for v in val]
 # missing values for a polynomial coefficient S are m subset S
 nz=[packed(((miss>>i)&1)==0)for i in range(n)]
 allm=(1<<len(miss))-1; mp=[0]*N;mp[0]=allm
 for v in range(1,N):mp[v]=mp[v&(v-1)]&nz[(v&-v).bit_length()-1]
 C=[{}for _ in range(n+5)];T={}
 for s in sorted(range(N),key=int.bit_count,reverse=True):
  t=mp[(N-1)^s];a=z[s]
  while t and t.bit_length()in T:
   t1,a1=T[t.bit_length()];t^=t1;a^=a1
  if t:T[t.bit_length()]=t,a
  elif a:
   for w in range(16):
    p=(a>>(64*w))&msk
    if p:matadd(C[s.bit_count()+w.bit_count()],p,0)
 assert len(T)==len(miss)
 eq={};Q=[0]*(n+5);H=[0]*(n+5)
 for t in reversed(range(n+5)):
  for v,c in C[t].values():matadd(eq,v,0)
  H[t]=len(eq);Q[t]=[v for v,m in eq.values()]
 def degree(q):return max((j for j in range(n+5)if any((v&q).bit_count()%2 for v in Q[j])),default=-1)
 p=[1,14,15,18,34,16,35,8][k-1]
 f=qY[p]^qY[u[3]]
 ft=[packed(f[0,:4]),packed(f[0,4:8])]
 dp=degree(1<<p);df=degree((1<<p)^(1<<u[3]))
 independent=np.all(qY[p].reshape(-1,4)==qY[p].reshape(-1,4)[:,:1])
 fee=[j for j in range(lo,hi) if d[j].startswith(('CCX','CCZ','CSWAP'))]
 good=[a for a in range(2,len(H))if H[a] and a-2+H[a]==len(fee)-1 and a-2==dp and df<a and independent and ft[0]in(1,14)and ft[1]in(0,15)]
 log('case',k=k,window=(lo,hi),x_count=nc*16,step=1<<shift,H=H[2:],pin=p,independent=bool(independent),basis=b,free=u,paid=fee,degree_P=dp,degree_F=df,F=ft,saturated_cut=good)
 return bool(good)
ok=[k for k in range(1,9)if one(k)]
log('end',certificates=ok)
```