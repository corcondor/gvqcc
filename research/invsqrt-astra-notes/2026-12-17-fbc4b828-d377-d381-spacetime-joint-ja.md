# 逆平方根 D377, D378, D381｜測定直後の読取りを分け、E と W が同時にある時刻を作る

2026-12-17 JST。36Q・33一般角・期待6Tを維持。比較は同じD193からの**全回路**であり、各段の累積差を足し算しない。D377は全域照合のみの中間版、D378とD381はそれぞれ公式両saltで確認。提出なし。D381でも 1,390 未満は未達。

|版|採用ガードの確率|対象区間の期待paid|全回路期待paid|全回路期待費用|命令|反応深さ|
|---|---:|---:|---:|---:|---:|---:|
|D193|0|133/4|1391.71875|58646.143456|42045|1306|
|D352|3/8|1061/32|1391.625|58642.768456|43690|1323|
|D377|1/2|265/8|1391.59375|58641.643456|44446|1323|
|D378|5/8|1059/32|1391.5625|58640.518456|44450|1323|
|D381|3/4|529/16|1391.53125|58639.393456|44432|1322|

## 1. 何を固定して、何を外したか

親 [D193](https://github.com/corcondor/gvqcc/commit/e1cb722adf64fd12b44690e302e95e7ecd2093d1) `f645cb0c6e62aa292a882d8f3cb516e2b0807096f705940e324e795c88835000` のKMXを宣言23行込み1始まりで数える。L33716…34980を置換、他は同一。直前は [D346–352](https://github.com/corcondor/gvqcc/blob/0516f33505a088c363e59686f46380ea335144a3/research/invsqrt-astra-notes/2026-12-17-11e46dfc-d346-d352-quartic-paired-guard-ja.md)、その土台は [D325/329](https://github.com/corcondor/gvqcc/blob/39cc615c1c10914860b00624456a21c355c0f8c5/research/invsqrt-astra-notes/2026-12-17-ec4a1349-d325-d329-guarded-second-carry-ja.md)。[D316–323](https://github.com/corcondor/gvqcc/commit/4a1ee4dfa605050728636ce2f7a7ad5da33f7a43) の生成式側の固定条件とも比較した。

D325系は第1段キャリーをq7に保存し、L34132の再計算を除く。一方、前提となる積の早期消去の返済が後で必要になる。次の段で L34258 `HMR q23 b2008` の結果 m が0なら G の生成を遅らせて q25 を空けられる。L34360 の消去前に `SWAP q7 q25`、L34428 の b1617 の後で q25 に残した積を使い、L34430 `CCX q18 q4 q15` を省く。新たな外側ガードが通ったときだけこの差が期待1/4。従って累積削減は「外側の発火率×1/4」。今回はこの入口を増やす。元の量子入力での0判定を古典分岐とはしていない。

[KICKMIX §II.1 式(1)・§III.1.3](https://arxiv.org/html/2610.23832v2#S2.SS1) と [Kornerupほか §2.3](https://arxiv.org/html/2110.08973v3#S2.SS3)：測定ビットの確定後に符号を戻す。測定した値そのものは既に消えている。[#652 の履歴変換](https://github.com/corcondor/gvqcc/blob/fe718208437bf78b64b3d25756a9064e21b6c610/research/invsqrt_joint_measurement_syndrome/JointSyndrome.lean) と違い、本実験では履歴を名前ごと同じに保つ。[Arithmetic tensor geometry §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf) は値を使う点を選ぶ発想。幾何学価格からpaidを導いてはいない。

## 2. 測定の直後にだけ存在する自由度

xᵢ=qᵢ@33716、加法はXOR。D352の変数を使用。σは元の b2010 符号 `U+A+U(x5+x6+x10+x33)+x6 B+x11 M`。Δ474は親と変更した列の「b474を係数に持つZ/CZ符号和の差」。i=b1985、p=b474、s=b2010。残り2つの係数は b514,b512 で、いずれも「測定で得た古典ビット」を指す。

許される列uはその瞬間の1、実生存した単線、または異なる2線の積。m=0 と m=1 の評価値を上下に積む。m確定前に同じ列uが必要なら (u,u) のみ許す。m確定後は (u,0),(0,u) が使える。途中でデータを書き換えなくても、**最後のCCX直後と次のCCX直後にしか列を作らない方式は、HMRの間で得たガードを使える機会を落とす**。

* D375: 後のCCXから列を分けるだけでは不成立。D376: L34258 の直後で現存する全線にガードを許すと、i=1で旧方式1,834列・階数1,342から4,064列・階数2,252へ。列数を増やしたこと自体は高速化ではない。候補生成は x=1…512 と rng327 の標本の和集合8,294点。4タグを下位から474,514,512,2010とした通過マスクは2,4,6,9,11,13,15。1,8は駄目でも **9=Δ474+σ はZ/CZ等の540項、33箇所**で払えた。
* D377では (i,p,s)=(1,1,1) を増やす。D378は `BIT_INVERT b2010 if b474` を前後に置き、D352の2種類の4次分解を p+s で選ぶ。i=1で必要な残差は `p Δ474 + s σ = p(Δ474+σ) + (p+s)σ`。左辺を別々に払う制約を外す。後項は q25 由来の4次符号と一括で従前の q24 生成・CCZのまま処理。i=0ではこの4次分解は使わない。

## 3. D381: 位相を払う座標の生成時刻も変える

i=0でD378の日程のままでは、列を分けても階数2,219、マスク9は入らなかった。L34193の `HMR q30 b1616` でq30が0になり、Gを要するWの最終消去はL34258。従来はこの後 L34320 にEをq30へ作っていた。L34318…34323の反転ガード付きの2ゲートをそこから削除し、i=0でだけL34258の**直前**に以下の順で置く。

```text
CX q35 q31
CX q5 q31
CX q8 q31
CX q8 q26
CCX q26 q31 q30
CX q8 q30
CX q8 q26
CX q8 q31
CX q5 q31
CX q35 q31
```

これならq26,q31を元に戻しつつ q30=E と q23=W の両方に触れる。mを知るのはあくまでW消去後。積 E·W は確定前の共通列として追加できる。4,025列、階数2,220でマスク9が528項に分解。i=0でも p=s=1 に適用でき、新しい外側ガードは `i ∨ (p=s)`。i=1は変えない。全体で 3/4 × 1/4 = **3/16 paid**、費用6.75減（D193比）。静的paid 1,497はD352と同じで、全命令数は増えた。成功条件は「両方の測定符号を同時に取れる」だけでなく、**一方の測定が確定する前に、必要な別の積を作り、その生成に借りた線をその場で戻せる**こと。

## 4. 原票と検証範囲

各版とも全3,133,452合法入力をビット集合で保持し、測定履歴を形式ブール変数とした。回路間で同名のHMRを対応させ、境界で全36線・全6,112古典ビット、符号差多項式の非零係数はいずれも0。この区間に一般角はなく全33角が前後で同一。独立の再生成時にもKMBをシリアライズし同じSHAを得た。Leanでの型検査とは区別する。

* D377 `2a92698c6adaad4268f194f7136faceecacaadb824cec38eaa365ad0602f7992` 462,535 B、置換3,666行。原実行コード `2073e455bb8f1c4c142acedb24e7d986f8c4f9e582caecae2192aee01c463302`、PID6、CPU 15.44343秒、壁 15.46231秒。
* D378 `097a5bffdabb5fda955039fffcaac3dc85f61e2a5dc9afabead7cb8e97c13e1c` 462,555 B、置換3,670行。原実行コード `37eea59dde283f1af96754d0e0624c84046374bfafdf3b3ec11abe46e049af54`、PID6、CPU 13.76596秒、壁13.80769秒。
* D381 `fbc4b82800a67579f417538890a91e71096b11ae2297f5edf4e14c143bb24c0c` 462,681 B、置換3,652行。原実行コード `8474af84d1f13fadc78d7d1315a151b3f40b18a88f2cc4ec10ddf15922d5dd2a`、PID6、CPU 13.26644秒、壁13.28423秒。
* Native 65,536件 rng1453 simulator175、入力列SHA-256 `f0fd11ccabbb937a690cfc78394e0d9dd97d945f778ac78146901fe6939de8e4`。同一パネルD193 1391.70878601、D378 1391.57208252、D381 1391.54090881、データ・作業線・位相の差0。
* 公式 `verify_submission_invsqrt.py` SHA-256 `ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a`。既存ラッパー `d11_certify.py` SHA-256 `e33ade6e8ce0de28c8828544fb98dacd9b26e735fd5b7aedc23ebaeb18557c0e` で各版に `nice -n 17 python -Bu d11_certify.py CHILD.kmb VERIFIER_DIR --shots 64 --batch 5376 --workers 4 --salts default notebook`。各salt 583/583、200,540,928ショット、最悪x=716、比率0.9985689384124458、rotation_eps=3.034714522048628e-13。各版1回ずつ。中断なし。下は各原票の該当数値とSHAで、バイナリ・個別ログは公開しない。

|版|salt|実測paid|実測費用|秒|原票SHA-256|
|---|---|---:|---:|---:|---|
|D378|default|1391.5623940515525|58640.514583844546|316.28|7035c20a9e3acee6c2473e521156669fc6490b8ed2c30e69a05f03dc50cf7517|
|D378|notebook|1391.562187924053|58640.50972591349|343.47|6ee48b52e454fd51128751dbaa9fc79a42e52c6ca618304bfa9a89ae8e50592e|
|D381|default|1391.5316057727628|58639.40594865363|317.9|a48579d88ffbf799d40d79d4f8a0fd61132ca613abf40f8fe6046dab667aff65|
|D381|notebook|1391.5313251716877|58639.39740367472|311.63|bf9efd889cc42d61d769c5b7e1192ef4568dbd8f844abdc854813e2811d1f418|

### 再生成・独立照合

[D352の固定ノート](https://github.com/corcondor/gvqcc/blob/0516f33505a088c363e59686f46380ea335144a3/research/invsqrt-astra-notes/2026-12-17-11e46dfc-d346-d352-quartic-paired-guard-ja.md) の再生用Pythonを指示通り組み、末尾に以下を改行1個で続けた rebuild_d381.py の SHA-256 は e420003e50d41f0d5d6eac54b82c4f8114595661d944c2ac14f9f1d36b564fe4。Python3.12.16、NumPy2.3.5、KickMix1.0.0。OPENBLAS_NUM_THREADS=1 nice -n 17 python -Bu rebuild_d381.py D193.kmb で再生成。同じSHA・全域検証・期待paidを照合。公式検証は別手順。

```python
# Append to rebuild_d352.py; a already contains make(), never apply make twice.
def decode(lines,q,m=0,pool=None,m0=0,extra=False):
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
   if extra and p[1]==2008:put(j,range(36))
  elif op=='X':q[p[0]]^=M0
  elif op=='CX':q[p[1]]^=q[p[0]]
  elif op=='SWAP':q[p[0]],q[p[1]]=q[p[1]],q[p[0]]
  elif op=='CCX':q[p[2]]^=q[p[0]]&q[p[1]];put(j,p[2:])
  else:assert op in ('Z','CZ','CCZ','NEG')
 assert not stack and f==1
 return q,v,J,labels

def joint0(m0,extra=False):
 for j,g,p,f,q,b in replay(0,33716,xx,lines=d):
  if j==33716:break
 x,r,J,L=decode(o,q,m0=m0)
 pools=[{},{}];v=[]
 for m in [0,1]:
  y,s,P,V=decode(a,q,m,pools[m],m0=m0,extra=extra);assert x==y
  v.append([p^q for p,q in zip(r,s)])
 keys=list(dict.fromkeys(list(pools[0])+list(pools[1])))
 k0=a.index('HMR q23 b2008')+1
 L=len(xx);X=[];Y=[]
 for key in keys:
  a0=pools[0].get(key,0);a1=pools[1].get(key,0)
  if a0==a1 and (not extra or key[0]<k0):
   X.append(a0^(a1<<L));Y.append((*key,-1))
  else:
   assert key[0]>=k0
   if a0:X.append(a0);Y.append((*key,0))
   if a1:X.append(a1<<L);Y.append((*key,1))
 R=rankker(X)[0];out={}
 for k in range(1,16):
  target=expr(k,v[0])^(expr(k,v[1])<<L)
  z=solve(R,target)
  if z is not None:out[k]=[Y[j]for j in loc(z)]
 return R,Y,out
def frame():
 global a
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
 R,Y,out=joint0(1,True)
 assert sorted(out)==[2,4,6,9,11,13,15]
 adds={}
 for j,t,h,m in out[9]:
  assert a[j-1].startswith(('BIT_INVERT b2032','CCX ','HMR q23 b2008'))
  cmd='NEG' if t==-1 else f'Z q{t}' if t==h else f'CZ q{t} q{h}'
  adds.setdefault(j,{}).setdefault(m,[]).append(cmd)
 log("open",rank=len(R),columns=len(Y),hit=len(out[9]),placements=len(adds))
 mark=flag=flip=0;seq=[]
 for j,x in enumerate(a,1):
  if x=='BIT_INVERT b2032':mark^=1
  if x=='BIT_INVERT b1985':flag^=1
  if x=="BIT_INVERT b2008":flip^=1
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
  if j in adds:
   assert mark
   z=adds[j]
   plus=z.get(flip^1,[]);minus=z.get(flip,[])
   op=z.get(-1,[])+g(2008,plus)
   if minus:op+=['BIT_INVERT b2008']+g(2008,minus)+['BIT_INVERT b2008']
   seq+=g(2032,g(474,op))
 assert not flag and not flip
 print('placements',len(posts))
 return seq

def widen(first=False):
 seq=frame()
 marker=seq[32:41]
 assert marker==seq[-9:]
 # union of disjoint classical cases; no quantum case split.
 mark=marker+g(2010,g(1985,['BIT_INVERT b2032']))
 if not first:mark=['BIT_INVERT b1985']+g(1985,marker)+['BIT_INVERT b1985']+g(1985,['BIT_INVERT b2032'])
 ix=seq.index('HMR q24 b1993')+9
 old=quartic()[14:]
 new=quartic(True)[14:]
 assert seq[ix-len(old):ix]==old
 b=['BIT_INVERT b2010 if b474']
 seq[ix-len(old):ix]=b+['BIT_INVERT b2010']+g(2010,old)+['BIT_INVERT b2010']+g(2010,new)+b
 return seq[:32]+mark+seq[41:-9]+mark

test377=widen(True)
verifychild(test377,'2a92698c6adaad4268f194f7136faceecacaadb824cec38eaa365ad0602f7992',Fraction(265,8))
test378=widen()
verifychild(test378,'097a5bffdabb5fda955039fffcaac3dc85f61e2a5dc9afabead7cb8e97c13e1c',Fraction(1059,32))
# Append to rebuild_d378.py; reuse existing quartic-seeded a from make() exactly once.
def shift():
 seq=a[:]
 ix=seq.index('HMR q23 b2008')
 j=seq.index('CCX q26 q31 q30')
 assert seq[j-2:j+4]==d[34318:34324]
 seq[j-2:j+4]=[]
 new=d[34314:34318]+d[34320:34322]+d[34314:34318][::-1]
 seq[ix:ix]=['BIT_INVERT b1985']+g(1985,new)+['BIT_INVERT b1985']
 return seq

def condition(bit,yes,no):
 return g(bit,yes)+(['BIT_INVERT b'+str(bit)]+g(bit,no)+['BIT_INVERT b'+str(bit)] if no else [])
def frame():
 global a
 a=shift()
 posts={}
 for i in (0,1):
  for extra in (False,True):
   R,Y,out=joint0(i,extra)
   log('joint',m=i,extra=extra,q2=len(R),n=len(Y),hit=[(m,len(z))for m,z in out.items()])
   for k,b in ([(9,474)] if extra else [(2,514),(4,512)]):
    for j,t,h,m in out[k]:
     assert a[j-1].startswith(('BIT_INVERT b2032','CCX ','HMR q23 b2008'))
     cmd='NEG' if t==-1 else f'Z q{t}' if t==h else f'CZ q{t} q{h}'
     posts.setdefault(j,{}).setdefault((i,b,m),[]).append(cmd)
 marker=condition(1985,['BIT_INVERT b2032'],['BIT_INVERT b2010 if b474']+condition(2010,[],['BIT_INVERT b2032'])+['BIT_INVERT b2010 if b474'])
 mark=flag=flip=0;seq=[]
 for j,x in enumerate(a,1):
  if x=='BIT_INVERT b2032':mark^=1
  if x=='BIT_INVERT b1985':flag^=1
  if x=="BIT_INVERT b2008":flip^=1
  if j in [33,len(a)]:seq+=marker
  else:seq.append(x)
  if j in posts:
   assert mark
   ops=[]
   for b in (514,512,474):
    q=posts[j];yes=[];no=[];common=[]
    chunks={-1:[],0:[],1:[]}
    for m in (-1,0,1):
     p0=q.get((flag,b,m),[]);p1=q.get((flag^1,b,m),[])
     z=[t for t in p0 if t in p1]
     chunks[m]=z+condition(1985,[t for t in p1 if t not in z],[t for t in p0 if t not in z])
    ops+=g(b,chunks[-1]+condition(2008,chunks[flip^1],chunks[flip]))
   seq+=g(2032,ops)
 assert not flag and not flip and seq[32:32+len(marker)]==seq[-len(marker):]
 print('placements',len(posts))
 return seq
def full():
 seq=frame()
 ix=seq.index('HMR q24 b1993')+9
 old=quartic()[14:]
 new=quartic(True)[14:]
 assert seq[ix-len(old):ix]==old
 b=['BIT_INVERT b2010 if b474']
 seq[ix-len(old):ix]=b+['BIT_INVERT b2010']+g(2010,old)+['BIT_INVERT b2010']+g(2010,new)+b
 return seq

test381=full()
verifychild(test381,'fbc4b82800a67579f417538890a91e71096b11ae2297f5edf4e14c143bb24c0c',Fraction(529,16))
```
