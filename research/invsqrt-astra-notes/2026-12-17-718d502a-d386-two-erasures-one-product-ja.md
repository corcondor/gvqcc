# 逆平方根36Q D386：2つの測定符号に同じ二次積を渡す

2026-12-17 JST。比較親は [D193](https://github.com/corcondor/gvqcc/commit/e1cb722adf64fd12b44690e302e95e7ecd2093d1) `f645cb0c6e62aa292a882d8f3cb516e2b0807096f705940e324e795c88835000`、直前は [D381](https://github.com/corcondor/gvqcc/blob/8f5594132d270a5a6e48deae01e3781e7d03eb66/research/invsqrt-astra-notes/2026-12-17-fbc4b828-d377-d381-spacetime-joint-ja.md)。D386は **全回路の実行期待paid 1,391.4375、期待費用 58,636.018456**。D381から−3/32、D193から−9/32。36Q、古典6,112bit、33一般角、期待6T。目標1,390未満には未達。提出なし。

## 何を変えたか

PCはD193のKMXで宣言23行込み、1始まり。置換はL33716…34980。[D325/329](https://github.com/corcondor/gvqcc/commit/39cc615c1c10914860b00624456a21c355c0f8c5) はL34258 `HMR q23 b2008` の測定結果 m=0 の場合だけGの生成を遅らせ、q25を第2キャリー保存に使えた。[D346–352](https://github.com/corcondor/gvqcc/commit/0516f33505a088c363e59686f46380ea335144a3) と D381 はこの方式を使える外側ガードを i=b1985、p=b474、s=b2010 として i∨(p=s) まで拡張した。**m=1 のときは測定符号のためGが必要**。単に旧q25を空ける案では同じ操作を移植できない。

[KickMix §II.1 式(1)・§III.1.3](https://arxiv.org/html/2610.23832v2#S2.SS1)、[Kornerupほか §2.3](https://arxiv.org/html/2110.08973v3#S2.SS3) に沿って、測定符号を補正できる時刻とデータの消去時刻を分離。[Soeken 式(4)](https://arxiv.org/abs/2005.01778) の二入力積とアフィン和で補正の共通因子を探した。[Arithmetic tensor geometry §17.2、Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf) のラベルの最終使用点と配置をヒントにしたが、幾何価格をゲート費用に換算していない。[PR #652](https://github.com/corcondor/gvqcc/blob/fe718208437bf78b64b3d25756a9064e21b6c610/research/invsqrt_joint_measurement_syndrome/JointSyndrome.lean) のコイン基底変換と違い、各測定の対応は同名で固定。過去比較は [D280–286](https://github.com/corcondor/gvqcc/commit/1543a0ad205d5512b8b6a4b6dccdba3b54239758) に記載。全枝・全文献読了の主張ではない。

## 新しい生成式と寿命

xᵢ=qᵢ@33716、+はXOR、積はAND。a=x5, c=x10, e=x12, f=x20, r=x33。Tはブール中間値でTゲートとは別。外側ガード内の m=1 の実命令を変更した。

- F=(e+r)(c+r), F′=F+(1+e+r+c+f)(a+f), P=(a+c)(a+e), T=(1+c+f)(a+c+F′+P)+a。
- J=F′+T、G=(e+r+c)f+(e+1+F)(e+r+c+f)、**h=(c+f)(c+r)** と置くと
  - G=(c+e)h+f
  - J=(a+e)h+a+ae+cf+ef+ac
- 共通の積 h を1本作ると、どちらの三次項も既存線とのCZで返る。aは L34678 で更新され、Gを清算する L34920 では使えない。G式はaを必要としない。この非対称性が寿命の条件になる。

1. L34317後のq26を `CX q8 q26` で元に戻し、q31へJを置く。q25=G、q30=E。ここで `HMR q8 b2012`。Tは x5,10,12,20,26,33,35 と G,J,E のアフィン・二次積の張る空間に入るので有料なしで補正できる。
2. L34360相当で `SWAP q7 q8`。L34428のb1617を得てからq8の保存値を使い、L34430相当の再計算を除く。b2014の消去でq8を返す。EはG,Jと上記生存線からの二次符号で `HMR q30 b2019` を清算。次に `HMR q31 b2020`。
3. L34658の後、L34678の前、b2020=1ならq31にhを作り、Jを清算。そのまま L34920 相当の `HMR q30 b2030` まで保存。b2030=1ならGを清算。b2020=0,b2030=1だけは従来のCCZを使う。最後に `HMR q31 b2031`、必要なときだけhの因子をCZで読む。物理q12,q33の反転を式に代入して補正を生成。
4. 旧タグ別のZ/CZはそのまま流用せず、b2008の確定直後で列を分け、b514, b512, Δ474+σ の順に D381 の方法で再計算。8,294点の合成用パネルで i=0 は4,019列→階数2,214、分解長536,499,539、i=1 は4,058列→階数2,246、544,498,538。これは合成用の数値で全域証明とは別。

この枝で旧費は b1617 と b2030 に各1/2、計1。新費は b2020 のときの h に1/2、¬b2020∧b2030 のCCZに1/4、計3/4。各測定結果はその時点で得てから使う。外側ガード×m=1の発火率3/8をかけると、**D381比 3/8×1/4=3/32 paid、費用3.375減**。

## 実測と棄却条件

- D386 `718d502a62d9e41dd51c332e5b48018690d6fc856d946b9376dcd47f9b4bf883`、468,076 B。区間4,407行、期待133/4→1055/32。全45,187命令、静的paid 1,498、反応深さ1,322。増えた静的命令を削減とはしていない。
- 原生成・検証コードSHA-256 `b5be644026a4b42968984c61ee41b1acc23d7889fc1e280532b89a198f834bcb`。PID6、CPU19.29541秒、壁19.32018秒。対象区間出力命令列SHA `14d691c93b313dfae2ab40e70e09cc5f826b1cde706f2ead0db4c818af239a58`。
- 全3,133,452入力のビット集合×全形式HMRの多項式係数比較で36線・全古典ビット・相対位相差0。一般角は区間外で不変。さらにNative 65,536件 rng1453 / simulator175でデータ・復元・位相差0、実行paidはD193の1,391.70878601→1,391.4186553955078。再生成時にKMBのSHAと全域差を再照合。Lean型検査ではない。
- hを早くから保持する別案では、F′,Tを保ったままPをhに替えるだけでは不足。代表例ではA′がL34223直後の一次・二次符号に入らず b1999 を返せない。またEの代わりにRを先置きしてq25の4次符号を解く案も、採用Pの場合2断面の共通候補15面（x25のみ）、14面（x25+σ）から、両断面を同じアフィン式でつなぐ段階でそれぞれ0。いずれもこの生成・符号モデルだけの棄却。
* 公式 `verify_submission_invsqrt.py` SHA-256 `ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a`。既存ラッパー `d11_certify.py` SHA-256 `e33ade6e8ce0de28c8828544fb98dacd9b26e735fd5b7aedc23ebaeb18557c0e` で本版に `nice -n 17 python -Bu d11_certify.py CHILD.kmb VERIFIER_DIR --shots 64 --batch 5376 --workers 4 --salts default notebook`。各salt 583/583、200,540,928ショット、最悪x=716、比率0.9985689384124458、rotation_eps=3.034714522048628e-13。本版1回ずつ。中断なし。下は各原票の該当数値とSHAで、バイナリ・個別ログは公開しない。

|版|salt|実測paid|実測費用|秒|原票SHA-256|
|---|---|---:|---:|---:|---|
|D386|default|1391.4381443672187|58636.041081707364|327.67|08773cab93a03998a0d7f37eeb14cde72f440a22afc83651b0a71475f418aa17|
|D386|notebook|1391.437463334168|58636.017024433626|318.54|e25e963d2b8996f5ef16d439b9cbe89f3bb7207e89d5340d1a22886c5057ad74|

### 再生成・独立照合

[D381の固定ノート](https://github.com/corcondor/gvqcc/blob/8f5594132d270a5a6e48deae01e3781e7d03eb66/research/invsqrt-astra-notes/2026-12-17-fbc4b828-d377-d381-spacetime-joint-ja.md) の再生用Pythonを指示通り組み、末尾に以下を改行1個で続けた rebuild_d386.py の SHA-256 は b18459fc677a295f12aed0fe6743f4b4f06af042acb3677c94c44cf528484e35。Python3.12.16、NumPy2.3.5、KickMix1.0.0。OPENBLAS_NUM_THREADS=1 nice -n 17 python -Bu rebuild_d386.py D193.kmb で再生成。同じSHA・全域検証・期待paidを照合。公式検証は別手順。

```python
# Append to rebuild_d381.py; variable a is already shifted.
def alt_shift():
 seq=a[:]
 q=inputq
 x,y,n,u,b,t,l,r,v=[q[i]for i in (5,6,10,11,12,20,26,33,35)]
 F=(b^r)&(n^r);H=b^r^n^t;F1=F^((O^H)&(x^t))
 P=(x^n)&(x^b);T=((O^n^t)&(x^n^F1^P))^x
 Q1=F1^T^t^l^r^v;E=T^((l^T)&(x^v^Q1^T))
 G0=((q[12]^q[33]^q[10])&q[20])^((q[12]^O^F)&H)
 VZ={i:q[i] for i in [5,10,12,20,26,33,35]}
 VZ[12]^=O
 V1=VZ|{25:G0,31:F1^T}
 V2={i:VZ[i] for i in [5,10,12,20,33]};V2[33]^=O
 V3={i:V2[i]for i in [10,12,20,33]}
 uv=(q[10]^q[20])&(q[10]^q[33])
 u=bridge([exp(V2,q[10]^q[20]),exp(V2,q[10]^q[33])],31)
 # q31 = FT after CB, use q8 for c5 product
 prepare=['CX q8 q26','CX q8 q31']+xor_ops(bx(20,26,33,5),31)+['HMR q8 b2012']+g(2012,ph(V1|{30:E},T))
 refund=['HMR q30 b2019']+g(2019,ph(V1,E))
 sig=g(2020,u+ph(V2|{31:uv},F1^T))
 late=g(2030,ph(V3|{31:uv},G0))
 def alt(n,alt):return ['BIT_INVERT b2032']+g(2032,n)+['BIT_INVERT b2032']+g(2032,condition(2008,alt,n))
 def sub(i,j,v,b=0):
  seq[i:j]=alt(seq[i:j],v) if b==0 else condition(2008,v,seq[i:j]) if b==1 else v
 assert seq[1705:1707]==['HMR q30 b2030','PUSH_CONDITION if b2030']
 ix=seq.index('POP_CONDITION',1707)+1
 assert seq[ix]=='POP_CONDITION'
 sub(1706,ix,condition(2020,late,seq[1706:ix])+['HMR q31 b2031']+g(2031,g(2020,ph(V3,uv))),1)
 assert seq[1433]=='CZ q5 q31 if b514'
 sub(1434,1434,g(2032,g(2008,sig)),2)
 sub(1345,1359,[],1)
 sub(1282,1289,['X q12','X q33']+g(56,ph(V2,q[12]^O^F1)))
 sub(1244,1245,[])
 sub(1230,1242,['HMR q31 b2020'],1)
 sub(1185,1202,refund)
 sub(1114,1127,[p.replace('q25','q8')for p in seq[1130:1140]],2)
 sub(1018,1020,['SWAP q7 q8'],2)
 sub(974,974,g(2032,g(2008,prepare)),2)
 return seq
def frame():
 global a
 a=alt_shift()
 posts={}
 for i in (0,1):
  for extra in (True,):
   R,Y,out=joint0(i,extra)
   log('joint',m=i,extra=extra,q2=len(R),n=len(Y),hit=[(m,len(z))for m,z in out.items()])
   for k,b in [(2,514),(4,512),(9,474)]:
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

test386=full()
verifychild(test386,'718d502a62d9e41dd51c332e5b48018690d6fc856d946b9376dcd47f9b4bf883',Fraction(1055,32))
```
