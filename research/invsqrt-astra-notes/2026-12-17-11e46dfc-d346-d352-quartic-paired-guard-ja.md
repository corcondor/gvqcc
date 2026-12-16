# 逆平方根36Q D346–352：4次符号を2平面に分け、別の測定が立つ場合にも2段目の作業線を渡す

**D329 → D348 → D352 の実行期待paid は 1391.68750 → 1391.65625 → 1391.62500**。相殺の手段を変えたため、同じ2段目のCCXを使わずに済む測定条件を1/8→1/4→3/8へ広げた。KMB全体で改善した量を比較し、版ごとのD193比を加算しない。36Q・古典6112 bit、一般角33、期待T=6、公式検証器の両salt完了、Kaggle提出なし。1,390未満の目標にはまだ届かない。

|版|置換区間の行数|区間期待paid|全命令数|静的paid|反応深さ|期待費用|
|---|---:|---:|---:|---:|---:|---:|
|D193|1265|133/4|42045|1484|1306|58646.143456|
|D329|2459|1063/32|43239|1492|1323|58645.018456|
|D348|2746|531/16|43526|1495|1321|58643.893456|
|D352|2910|1061/32|43690|1497|1323|58642.768456|

## 前提を何から何に変えたか

* PCは[D193](https://github.com/corcondor/gvqcc/commit/e1cb722adf64fd12b44690e302e95e7ecd2093d1)の宣言23行込みKMX、1始まり。L33716–34980を置換し、L34981以降は同一列。L33824 HMR q25 b1985 の結果が1の時は旧補正に戻す必要があった。[D316–323](https://github.com/corcondor/gvqcc/commit/4a1ee4dfa605050728636ce2f7a7ad5da33f7a43) の中間値変更と [D325/329](https://github.com/corcondor/gvqcc/blob/39cc615c1c10914860b00624456a21c355c0f8c5/research/invsqrt-astra-notes/2026-12-17-ec4a1349-d325-d329-guarded-second-carry-ja.md) の後段を保ち、**q25の測定で生じる符号を親の中間積で払う制約を外す**。続けて L33762–33771 のb2010符号と別払いの制約も外した。
* [D307–315](https://github.com/corcondor/gvqcc/commit/68c5409b491d5c3b034735e6d4cb482873a156a9)で固定したU,Fや[別の入口の670対](https://github.com/corcondor/gvqcc/commit/2269ca512972a8ec20af6cc4e2d13eca5f991786)の下界を新しい入口へ流用しない。[旧PR差分・原票の比較](https://github.com/corcondor/gvqcc/commit/1543a0ad205d5512b8b6a4b6dccdba3b54239758)と[#652の履歴変換](https://github.com/corcondor/gvqcc/blob/fe718208437bf78b64b3d25756a9064e21b6c610/research/invsqrt_joint_measurement_syndrome/JointSyndrome.lean)を区別。本件の履歴は同名コイン対応。
* 根拠は [KickMix §II.1 式(1)、§III.1.3](https://arxiv.org/html/2610.23832v2#S2.SS1) の測定符号・課金、[Soeken 式(4)](https://arxiv.org/abs/2005.01778) の2入力積、[Kornerupほか §2.3](https://arxiv.org/html/2110.08973v3#S2.SS3) の消去条件。[Arithmetic tensor geometry §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf) は最後の実読取りで座標を戻す発想だけ。以下の二平面選別はこの回路のために導出した必要条件で、論文の幾何価格にpaidを代入したものではない。関連範囲の照合であり他の全PRを確認済みとはしない。

## 2積の積を作るが、実際には1 CCX と 1 CCZ

xᵢ=qᵢ@33716、加法はXOR。D329の変数 F,U,M,B,A,P,F′,T,A′,W,E の定義は末尾quartic()に展開した。低位9変数 x5,x6,x10,x11,x12,x20,x26,x33,x35 は全512ラベルが出ること、x23,x25,x31 がその関数であることを全3,133,452点で確認した。L33832を先に相当位置に移してEをq9へ。q7=P、q8=T、q14=A′、q23=W、q31=Q′、q9=E が同時に生きる。q24は0。q7のHMR b2021より前が期限。使う座標を次の順のLSBから番号化する。

```
X = (1,x5,x6,x10,x12,x20,x26,x33,x35,F′,x11,W,A′,P,T,E)
Qj(X) = Xのj次以下の単項式を到達ラベル上で評価した線形包
f = x25
σ = U + A + U(x5+x6+x10+x33) + x6 B + x11 M
y = (pr+e)(st+l) + Q2(X)
```

解のマスク (p,r,s,t,e,l) は D348 の y=f に (8384,1088,51378,3628,184,18448)。D352 は b2010=1 の時 y=f+σ に (752,1094,35402,19546,30768,60034)。p,r等は同じ時刻に実際の線のアフィン結合で作る。q24 に pr をCCXで置き、(q24+e)·s·tをCCZで符号化する。残る l·q24、el、2次以下の項はZ/CZと定数で払う。HMR q24 b1993 の pr も同じ線から無料で返す。旧L33850のCCX、L33884のCCZ、L33975のHMRに対する置換であり、余分な有料積を足さない。

### 2平面でのふるい方

h が積の4因子の1つなら、冪等性から h·y は4次以下。K={h∈X : h·f∈Q4(X)} は14次元で、用いた基底マスクは (1,6,10,18,34,66,130,512,1026,2048,4098,8192,16386,32770)。そのうち z=x5+x11（1026）を除く13列を S とすると、S は (x5+xᵢ : i=6,10,12,20,26,33) の64点上の関数。f+x5+x35=f₀+zf₁ をこの座標で読む。f₁∉Q2(S)。D352では x5=x35=0 の切片から始め、残る切片との差は最後に元のX上で解く。

S のアフィン関数を a,b,c,d,e,l とし、積の形を ((z+b)a+e)((z+b+d)c+l) に限定する。この式の z による差分は ac(1+d)+al+ce。Q2(S,z)の寄与を入れると、**(a,c)を2ビットに固定した4切片ごとにf₁がSのアフィン関数でなければならない**。定数を除いた12座標の独立2平面数は4095×4094/6=2,794,155。3次元以上の切断やあらゆる回路を数えたわけではない。C++17でD348は3平面（最初の2マスク560,3244、定数なし）へ0.381465秒、D352は16平面へ0.476568秒。これはふるい単体の所要時間。残った平面で差分の線形方程式を解き、積を展開した f₀+b f₁+cde が Q2(S) に入るかを検査、最後に512ラベル全部で確認。例として差分と平面判定を下に添える。

## どこが純減か

b514とb512はD329同様に各々の符号を2経路で照合。親の有料積の並びへ挿すのではなく、変更後の実際の書込みの直後に限る。1..512 と NumPy seed 327 の7,800抽出との和集合8,294点で生成。b1985=0 は列1794、階数1310、323項と277項。b1985=1 は列1834、階数1342、326項と288項。合計32時点。タグ順を(b474,b514,b512,b2010)とした非零15マスク中、この辞書で通ったのは2,4,6。b2010単独は通らず、これをD352でq24の積から変更して支払った。

D348は g=¬b474·¬b2010、D352は g=¬b474·(¬b2010∨b1985)。b2032 に区間内だけ置き戻す。従来の第1キャリー保管でL34132を省く利得とL34883側b2030の新しいCCZが各1/2で相殺。g=1かつb2008=0なら、L34360の測定直前からq25を2本目のキャリー保存に回せる。L34428のb1617=1なら旧L34430のCCXが要らない。従ってD193比で 1/4×1/4=1/16、3/8×1/4=3/32。全ガードの依存込みで計算した上表と一致した。

## 全域、実ファイル、検証

3,133,452点をビット列で処理。全形式履歴を測定変数の多項式にして、窓出口の36線・古典6,112線・相対位相で全係数差0。測定順が違う場合も独立な同名コインを対応させる。窓内の一般角操作はなく、外側同一。Lean型検査ではなく、有限入力の計算機検証。

* D193 `f645cb0c6e62aa292a882d8f3cb516e2b0807096f705940e324e795c88835000`
* D348 `447ee8c5eb066d9c88cafd02003f32c1182e2f16264edf259a47210ba4bfea1b` 455,787 B。生成ソースSHA-256 `7ab05f373a99e3f6d4636f7bafc183caa670edde07c360a0c535665456969584`、PID6 CPU7.46589秒 壁7.47581秒。
* D352 `11e46dfc060f4a316cdc3c49787ee34a90156ac8cf119c8f934387130878ef14` 457,087 B。生成ソースSHA-256 `f46cea3977b492f45377782e2f83458920d0f328e1d93791615a8ba5e0af1d9a`、PID6 CPU10.99692秒 壁10.99887秒。
* Native KickMix 1.0.0、65,536点。rng1453、simulator175、入力列SHA-256 `f0fd11ccabbb937a690cfc78394e0d9dd97d945f778ac78146901fe6939de8e4`。D193 1391.70878601、D348 1391.67021179、D352 1391.63365173。データ・作業線・位相差は0。

* 公式 `verify_submission_invsqrt.py` SHA-256 `ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a`。既存ラッパー `d11_certify.py` SHA-256 `e33ade6e8ce0de28c8828544fb98dacd9b26e735fd5b7aedc23ebaeb18557c0e` で各版に `nice -n 17 python -Bu d11_certify.py CHILD.kmb VERIFIER_DIR --shots 64 --batch 5376 --workers 4 --salts default notebook`。各salt 583/583、200,540,928ショット、最悪x=716、比率0.9985689384124458、rotation_eps=3.034714522048628e-13。各版1回ずつ。中断なし。下は各原票の該当数値とSHAで、バイナリ・個別ログは公開しない。

|版|salt|実測paid|実測費用|秒|原票SHA-256|
|---|---|---:|---:|---:|---|
|D348|default|1391.6563273059153|58643.89567046243|329.14|ddef785588a92ad735e34334e3f5f636c36b6fa424c15043b272b2b5bb5f71b7|
|D348|notebook|1391.656931726176|58643.91603988049|341.31|425ec8db60296445361ba6c587ecae6fee92167a2ec15e9554bf2b9b2d7c1ff6|
|D352|default|1391.625582349953|58642.79001557088|346.34|f5e13814d6b67bdfb75f188da13f466970987c7b3d568dab8852719a45c107cc|
|D352|notebook|1391.6247340143952|58642.7603304285|345.55|1781e0cab72edcca47cd3af6a7ea0e20e1678a4ccbb8595de96a9810eecd8452|

### 再生成・独立照合

[D329固定ノート](https://github.com/corcondor/gvqcc/blob/39cc615c1c10914860b00624456a21c355c0f8c5/research/invsqrt-astra-notes/2026-12-17-ec4a1349-d325-d329-guarded-second-carry-ja.md)の再現用Pythonの末尾に下記のPythonを続けたものを `rebuild_d352.py` とする。連結後SHA-256 `054980b8e82417f42aa0e49d4bc4ae2b7b6fc0d0867d5708f69bf8c670d5a405`。Python3.12.16、NumPy2.3.5、KickMix1.0.0。親を別途指定し `OPENBLAS_NUM_THREADS=1 nice -n 17 python -Bu rebuild_d352.py D193.kmb`。再生時はバイナリをメモリ内で生成し、上記2つのファイルのSHAと出口の全係数・費用分数に対するassertを通した。ファイルを残すには verifychild の stream.getvalue() を別名に新規書出しする。

```python
# Append to rebuild_d329.py; A,V are its formal prefix and original interval.
from io import BytesIO
from hashlib import sha256
def bit(i):return 1<<i
def form(a,l):return expr(a,[bit(i) for i in l])
def bx(*ii):return sum(bit(i)for i in ii)
C0=36
def xor_ops(a,t):
 assert not ((a>>t)&1)
 return [(f"CX q{i} q{t}" if i!=C0 else f"X q{t}")for i in loc(a)]
def bridge(dd,target=None):
 q=list(dd);moves=[];piv=[]
 for ix in range(len(q)):
  m=q[ix]&~bit(C0)
  for i in piv:m&=~bit(i)
  assert m
  i=(m&-m).bit_length()-1
  piv.append(i);w=q[ix]^bit(i)
  moves+=xor_ops(w,i)
  for j in range(ix+1,len(q)):
   if q[j]&bit(i):q[j]^=w
 if target!=None:
  assert len(q)==2 and all(not (a&bit(target)) for a in dd)
  g=f"CCX q{piv[0]} q{piv[1]} q{target}"
 else:
  assert len(q)==3
  g="CCZ "+" ".join(f"q{i}"for i in piv)
 return moves+[g]+moves[::-1]
def g(b,t):return [f"PUSH_CONDITION if b{b}"]+t+["POP_CONDITION"] if t else []
def phase_basis(V):
 t=[(O,"NEG")]+[(v,f"Z q{k}")for k,v in V.items()]+[(V[k]&V[h],f"CZ q{k} q{h}")for k,h in combinations(V,2)]
 return t
def ph(V,f):
 t=phase_basis(V);z=solve(rankker([v for v,_ in t])[0],f)
 assert z!=None
 return [t[k][1]for k in loc(z)]
def exp(q,f): 
 vals=[O]+list(q.values());r=solve(rankker(vals)[0],f)
 assert r!=None
 return form(r,[C0]+list(q.keys()))

O=(1<<512)-1
def basis512():
 def readbit(pos):
  v=A[0][pos];assert not set(v)-{0}
  return np.unpackbits(np.frombuffer(v.get(0,0).to_bytes((N+7)//8,'little'),dtype=np.uint8),bitorder='little')[:N]
 raw=[5,6,10,11,12,20,26,33,35];ids=sum(readbit(q).astype(np.uint16)<<i for i,q in enumerate(raw))
 b,idx,inv=np.unique(ids,return_index=True,return_inverse=True)
 assert np.array_equal(b,np.arange(512))
 def small(pos):
  z=readbit(pos);assert np.array_equal(z,z[idx][inv])
  return int.from_bytes(np.packbits(z[idx],bitorder='little').tobytes(),'little')
 return {i:small(i)for i in raw+[23,25,31]}
inputq=basis512()
def quartic(second=False):
 q=inputq
 x,y,n,u,b,t,l,r,v=[q[i]for i in (5,6,10,11,12,20,26,33,35)]
 F=(b^r)&(n^r);F1=F^((O^b^r^n^t)&(x^t))
 P=(x^n)&(x^b);T=((O^n^t)&(x^n^F1^P))^x
 M=((x^b)&(n^r))^x^n^r;U=t^((x^b^t^r)&(M^t))
 Q1=F1^T^t^l^r^v;A1=Q1^u^q[31];A=F^U^t^l^r^v^u^q[31]
 W=q[23]^q[25]^b^t^l^v^r^O;B=M^W
 E=T^((l^T)&(x^v^Q1^T))
 F0=q[25]
 X=[O,x,y,n,b,t,l,r,v,F1,u,W,A1,P,T,E]
 V={i:q[i]for i in [5,6,10,11,12,20,26,33,35]}|{7:P,8:T,14:A1,23:W,31:A1^q[11]^q[31]}
 assert E==(q[26]^T)&(q[5]^q[35]^V[31]^T)^T
 v=d[33826:33840]
 V[9]=E
 if second:
  F0^=U^A^(U&(x^y^n^r))^(y&B)^(u&M)
  coeff=[752,1094,35402,19546,30768,60034]
 else:coeff=[8384,1088,51378,3628,184,18448]
 p,r,s,t,e,f=[expr(u,X)for u in coeff]
 p0=p&r
 u=bridge([exp(V,x)for x in (p,r)],24)
 v+=u
 v+=bridge([exp(V,x)for x in (s,t)]+[exp(V,e)^bit(24)])
 v+=ph(V|{24:p0},F0^((p0^e)&s&t))
 v+=["HMR q24 b1993"]+g(1993,ph(V,p0))
 return v
def make():
 # compressed D325 'a' marker at 33 and end frame
 seq=a[:]
 assert seq[32]=='BIT_INVERT b2032' and seq[-1]=='BIT_INVERT b2032'
 i=seq.index("PUSH_CONDITION if b1985")
 assert seq[i:i+173]==d[33825:33998]
 seq[i:i+173]=["BIT_INVERT b2032"]+g(2032,d[33825:33998])+["BIT_INVERT b2032"]
 seq[seq.index("HMR q7 b2021"):seq.index("HMR q7 b2021")]=g(1985,quartic())
 return seq
def decode(lines,q,m=0,pool=None,m0=0):
 q=q[:];v=[0]*len(flags);J={};labels=[];stack=[];B=[0]*6112;f=1
 def put(j,I):
  if pool is not None and j<a.index('BIT_INVERT b2032')+1:return
  for i in I:
   if not q[i]:continue
   for k,w in enumerate(q):
    if q[i]&w:
     if pool is not None:pool[(j,i,k)]=q[i]&w
 
 put(0,range(36))
 for j,u in enumerate(lines,1):
  op,*args=u.split()
  if op=='POP_CONDITION':f=stack.pop();continue
  w=f
  if 'if' in args:
   b=int(args[-1][1:]);args=args[:-2]
   if f and b in flags:
    assert op in ('Z','CZ','PUSH_CONDITION') and f==1,(j,op,f)
    w=2+flags.index(b)
   else:w=f and B[b]
  if op=='PUSH_CONDITION':stack.append(f);f=w;continue
  if not w:continue
  p=[int(g[1:])for g in args]
  if w>=2:
   assert op in ('Z','CZ');v[w-2]^=q[p[0]]&q[p[-1]];continue
  if pool is not None and j==a.index('BIT_INVERT b2032')+1:
   pool[(j,-1,-1)]=M0;put(j,range(36))
  if op=='BIT_INVERT':
   assert p[0] not in flags;B[p[0]]^=1
  elif op=='HMR':
   q[p[0]]=0;B[p[1]]=m if p[1]==2008 else m0 if p[1]==1985 else 0
  elif op=='X':q[p[0]]^=M0
  elif op=='CX':q[p[1]]^=q[p[0]]
  elif op=='SWAP':q[p[0]],q[p[1]]=q[p[1]],q[p[0]]
  elif op=='CCX':q[p[2]]^=q[p[0]]&q[p[1]];put(j,p[2:])
  else:assert op in ('Z','CZ','CCZ','NEG')
 assert not stack and f==1
 return q,v,J,labels

def joint0(m0):
 for j,g,p,f,q,b in replay(0,33716,xx,lines=d):
  if j==33716:break
 x,r,J,L=decode(o,q,m0=m0)
 pools=[{},{}];v=[]
 for m in [0,1]:
  y,s,P,V=decode(a,q,m,pools[m],m0=m0);assert x==y
  v.append([p^q for p,q in zip(r,s)])
 keys=list(dict.fromkeys(list(pools[0])+list(pools[1])))
 k0=a.index('HMR q23 b2008')+1
 L=len(xx);X=[];Y=[]
 for key in keys:
  a0=pools[0].get(key,0);a1=pools[1].get(key,0)
  if a0==a1:
   X.append(a0^(a1<<L));Y.append((*key,-1))
  else:
   assert key[0]>k0
   if a0:X.append(a0);Y.append((*key,0))
   if a1:X.append(a1<<L);Y.append((*key,1))
 R=rankker(X)[0];out={}
 for k in range(1,16):
  target=expr(k,v[0])^(expr(k,v[1])<<L)
  z=solve(R,target)
  if z is not None:out[k]=[Y[j]for j in loc(z)]
 return R,Y,out
def full():
 global a
 a=make()
 posts={}
 for i in (0,1):
  R,Y,out=joint0(i)
  log('joint',m=i,q2=len(R),n=len(Y),hit=[(m,len(z))for m,z in out.items()])
  assert sorted(out)==[2,4,6]
  for k,b in [(2,514),(4,512)]:
   for j,t,h,m in out[k]:
    assert a[j-1].startswith(('BIT_INVERT b2032','CCX '))
    cmd='NEG' if t==-1 else f'Z q{t}' if t==h else f'CZ q{t} q{h}'
    posts.setdefault(j,{}).setdefault((i,b),[]).append(cmd)
 marker=['BIT_INVERT b2032']
 for n in [474,2010]:marker=[f'BIT_INVERT b{n}']+g(n,marker)+[f'BIT_INVERT b{n}']
 mark=flag=0;seq=[]
 for j,x in enumerate(a,1):
  if x=='BIT_INVERT b2032':mark^=1
  if x=='BIT_INVERT b1985':flag^=1
  if j in [33,len(a)]:seq+=marker
  else:seq.append(x)
  if j in posts:
   assert mark
   ops=[]
   for b in (514,512):
    p0=posts[j].get((flag,b),[]);p1=posts[j].get((flag^1,b),[])
    common=[x for x in p0 if x in p1];u0=[x for x in p0 if x not in p1];u1=[x for x in p1 if x not in p0]
    ops+=g(b,common+g(1985,u1)+(['BIT_INVERT b1985']+g(1985,u0)+['BIT_INVERT b1985'] if u0 else []))
   seq+=g(2032,ops)
 assert not flag
 print('placements',len(posts))
 return seq

def verifychild(lines,digest,fraction):
 obj=km.Circuit('\n'.join(d[1:33716]+lines+d[34981:])+'\n')
 stream=BytesIO();obj.to_file(stream,format='kmb')
 assert sha256(stream.getvalue()).hexdigest()==digest
 z=act(lines,*A[:2],True)
 assert z[:3]==V[:3] and avg(z[3])==fraction
 print(len(obj),obj.num_qubits,obj.num_bits,obj.reaction_depth(),len(stream.getvalue()),digest,avg(z[3]))
seq348=full()
verifychild(seq348,'447ee8c5eb066d9c88cafd02003f32c1182e2f16264edf259a47210ba4bfea1b',Fraction(531,16))
def extend(seq):
 marker=seq[32:41]
 assert marker==seq[-9:]
 # b474=0 and (b2010=0 or b1985=1), disjoint union.
 mark=marker+['BIT_INVERT b474']+g(474,g(2010,g(1985,['BIT_INVERT b2032'])))+['BIT_INVERT b474']
 ix=seq.index('HMR q24 b1993')+9
 old=quartic()[14:]
 new=quartic(True)[14:]
 assert seq[ix-len(old):ix]==old
 seq[ix-len(old):ix]=['BIT_INVERT b2010']+g(2010,old)+['BIT_INVERT b2010']+g(2010,new)
 return seq[:32]+mark+seq[41:-9]+mark

seq352=extend(seq348[:])
verifychild(seq352,'11e46dfc060f4a316cdc3c49787ee34a90156ac8cf119c8f934387130878ef14',Fraction(1061,32))

```

### 平面選別の再現

上の quartic() で F0 （2回目はσ加算後）、Xが決まった時点に次を入れ、各ケース1回だけ出力。左から f₁, S の13個を10進整数として渡す。x5=x35=0の代表を取る（その場合 x5+xᵢ=xᵢ）。列順は上記のKのz以外。2次と4次の根拠は実ゲートへ戻す前にのみ使う。

```python
def restrict6(term, zb):
    # x5,x6,x10,x11,x12,x20,x26,x33,x35 の順
    def lab(j):
        return ((j&3)<<1) | (zb<<3) | ((j>>2)<<4)
    return sum(((term>>lab(j))&1)<<j for j in range(64))
indices=[1,6,10,18,34,66,130,512,2048,4098,8192,16386,32770]
print(restrict6(F0,0)^restrict6(F0,1),*[restrict6(expr(k,X),0) for k in indices])
```

`g++ -std=c++17 -O3 d346scan.cpp -o d346scan`（実行系g++14.2）で作り、`./d346scan < two_lines.txt`。有効な2平面を標準出力、個数と秒を標準エラーに出す。探索時間は機種で変わる。3平面→16平面は候補の母集団変更で、通過数が減ったわけではない。

```cpp
#include <iostream>
#include <cstdint>
#include <chrono>
#include <algorithm>
#include <vector>
using namespace std;
using U=uint64_t;
U X[13],v[4096],t;
inline bool fits(U w){
 U b[64]={0};
 for(U x:X) {
  U z=x&w;
  while(z){
   int k=__builtin_ctzll(z);
   if(!b[k]){b[k]=z;break;}
   z^=b[k];
  }
 }
 U z=t&w;
 while(z){
  int k=__builtin_ctzll(z);
  if(!b[k])return false;
  z^=b[k];
 }
 return true;
}
int main(void){
 while(cin>>t){
  for(auto &u:X)cin>>u;
  auto begin=chrono::steady_clock::now();
  int good=0;
  for(int i=1;i<4096;i++)v[i]=v[i&(i-1)]^X[1+__builtin_ctz(i)];
  for(int i=1;i<4096;i++){
   U a=v[i];
   for(int j=i+1;j<4096;j++){
    if((i^j)<j)continue;
    U c=v[j];
    U q[4]={a&c,a&~c,~a&c,~a&~c};
    for(int k=1;k<4;k++)if(__builtin_popcountll(q[k])>__builtin_popcountll(q[0]))swap(q[k],q[0]);
    if(fits(q[0]) && fits(q[1]) && fits(q[2]) && fits(q[3])){
     good++;
     cout<<i<<" "<<j<<"\n";
    }
   }
  }
  cerr<<good<<" "<<chrono::duration<double>(chrono::steady_clock::now()-begin).count()<<"\n";
 }
}

```
