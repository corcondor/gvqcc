# 36Q 逆平方根 D553：同じ補正符号を「旧q8・新q8」に分け、安い経路を全履歴に開く

2026-12-17 JST。[D386の確定親](https://github.com/corcondor/gvqcc/blob/6dbe47a570093e0312ea02515d48c8fc12e70b92/research/invsqrt-astra-notes/2026-12-17-718d502a-d386-two-erasures-one-product-ja.md) から、**全体の期待実行paid 1,391.4375→1,391.34375（−3/32）、公式式による期待費用 58,636.018456→58,632.643456（−3.375）**。36Q、古典6,112 bit、一般角33、平均6 Tを維持。旧版の公式再走・提出なし。1,390未満はまだ達成していない。

|版|SHA-256|bytes|命令|静的paid|反応深さ|
|---|---|---:|---:|---:|---:|
|D386|718d502a62d9e41dd51c332e5b48018690d6fc856d946b9376dcd47f9b4bf883|468076|45187|1498|1322|
|D553|e039347e769dfa4c62363bdcce1056e31cf54bc0c599e8f4a7d79dedf48c81cb|467040|45055|1496|1320|

## 1. どの前提を動かしたか

PCは特記なければ旧親D386、KMX宣言23行込み1始まり。+はXOR。s=b2010（L33528 HMR q9）、p=b474（それより前に確定）、h=b1985（L33747 HMR q25）、m=b2008（さらに後のHMR q23）。[D325/329](https://github.com/corcondor/gvqcc/commit/39cc615c1c10914860b00624456a21c355c0f8c5)、[D346–352](https://github.com/corcondor/gvqcc/commit/0516f33505a088c363e59686f46380ea335144a3)、[D381](https://github.com/corcondor/gvqcc/blob/8f5594132d270a5a6e48deae01e3781e7d03eb66/research/invsqrt-astra-notes/2026-12-17-fbc4b828-d377-d381-spacetime-joint-ja.md)、D386の流れは外側の条件 g=b2032=h∨(p=s) で、遅延生成・共通積を使う経路を選んでいた。s+p=1,h=0 では4次符号を払う場所がなく、元の算術を使っていた。

[直前のD451–527](https://github.com/corcondor/gvqcc/blob/e51207c2ef117d3d8fae51f2c2535924c0098749/research/invsqrt-astra-notes/2026-12-17-718d502a-d451-d527-paired-direction-ja.md) はq9の生成を遅らせるためにhの高次符号そのものを別の二積分解へ替える試み。今回変えたのは **σの一部を払える最初の時刻**。hに関係なくs+pが早く分かっていることを使う。q9を遅らせる旧案の反例と矛盾しない。

一次資料：[KickMix §II.1 式(1)、§III.1.3](https://arxiv.org/html/2610.23832v2#S2.SS1) の測定符号と費用、[Kornerupほか §2.3](https://arxiv.org/html/2110.08973v3#S2.SS3) の履歴依存の清算、[Soeken §II (3)–(4)](https://arxiv.org/pdf/2005.01778) のXOR・積表現を区別した。[Arithmetic tensor geometry §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf) の「必要な場所までだけラベルを渡す」を、異なる時刻の物理線に置く判断に使った。幾何学価格のpaid換算ではない。[PR #652の履歴変換](https://github.com/corcondor/gvqcc/blob/fe718208437bf78b64b3d25756a9064e21b6c610/research/invsqrt_joint_measurement_syndrome/JointSyndrome.lean) と違い、ここでは同名のHMR出力を対応付けた。全GitHub・全文献読了、Lean型検査、新定理の主張はしない。

## 2. 生存する線は同じでも関数が違う

σはL33528直前のq9と、L33530–33563のNEG/Z/CZの符号ビットのXOR。この時点にあるp,sだけで t=p+s を作れる。親の安い経路にはすでに p(Δ474+σ) があるため、足りないのは tσ。従来はh=1でだけ、測定したq25の4次補正にtσを混ぜていた。新案ではその混合をやめ、h=1の4次補正はt=0側1種類とし、**tσはh=0/1共通の次の2点**で返す。

- 早：L33565直前。まだ旧q8があり、L33594でHMR q8 b2011が来る。σ₀=q8(q5+q10+q12+q33)。CZ4個。
- 遅：安い経路で L34765 HMR q7 b2021 の直前、q7をまだ読める。L34324のCCXを経た**新q8**を使用。σ₁は末尾 recipe の late、Z4個＋CZ26個。D553では早い追加がL33565–33572、遅い追加はL34612–34645、q7の測定はL34646。
- 各時刻で `BIT_INVERT b2010 if b474`、b2010のPUSH、Z/CZ、POP、再度同じBIT_INVERT。tは既知の古典量。未来のhを早い位置で使わないし、旧q8を遅い位置へ持ち越さない。外側のgは入口と出口の `BIT_INVERT b2032` で一律1にしてから戻す。g=0の旧命令が一部残っても実行されない。

検算：L33358直前の q5,6,8,9,10,11,12,20,24,25,26,33,35 の13ビットは全3,133,452入力で512語。指定した実時刻の各列とσは各語内で一致。D553で全HMR=0の経路に固定した候補生成時の一次・二次列（定数も含む）のGF(2)階数は下表。σは512語中220語で1。両時刻の**列の和**を許すと初めてσ₀+σ₁=σにできた。別時刻の線同士を掛けた列は入れていない。σの二次判定は表の座標だけの結論であり、全体の証明は§4。

|Q₂の評価列|量子線番号|元の階数|σを追加|
|---|---|---:|---:|
|早|5,6,8,10,11,12,15,20,23,25,26,33,35|88|89|
|遅|5,6,10,11,12,20,26,33,35,31,7,8,14,23|89|90|
|両方の和|上記の和集合|121|121|

消えた実行費：gを使える履歴は3/4から1へ。新しく通る1/4の中で、m=0なら第2桁上げ保持で条件付き1積の平均1/2を除去。m=1ならD386の共通積により枝内で1→3/4。両mは独立等確率。全体は (1/4)×((1/2)×(1/2)+(1/2)×(1/4))=3/32。正式には全ガードを多項式として再計算した。

## 3. 失敗から追加した条件

- D529–534：A=q14@33386、B=q23@33402、W=q15@33402、S=B+旧q25。旧q8,q9,q24,q25,A,B,Wから W,S を法として残る非零31方向のうち、Wの符号を既存の前後の二次辞書で精算する制限では元のq25方向しか残らなかった。Wが必要な側を保つ代理値 q25+(q11+S)χ も、この早い断面上のアフィンχと試した遅い座標では三次に落ちなかった。別の測定順は除外していない。
- D537–547：高位更新時に線を単純に空ける代わりに、次の桁上げを残して消去順を交換するモデルを検討。q23を残してq14を消せても、残した桁上げ自体の符号は指定した低側では三次。直後の単独q23の三次符号を1 CCZにするモデルも、許した一次因子法線128本から適合する3方向なし。この変更は採用しなかった。
- D550は遅いq23をSと同一視。実際は S+1+q12+q20+q26+q33+q35 なので、両タグに q6(1+q12+q20+q26+q33+q35) の符号差が出た。該当783,081入力、最初はx=1。D552で q6 q12 が余って783,085入力、最初は同じく1。いずれもデータ・古典差は0で、**相対位相だけ**が違う。D553では物理線値のまま辞書を取り直した。

## 4. 全域比較と公式検証

- D386 L33565–38122の4,558行を4,426行に変更。区間外同一、区間内にZ_POWなし。全xをビット集合、測定結果を形式ブール変数として、36本のデータ・作業線、全6,112古典ビット、符号差の全係数が同一。区間の期待paidは1279/32→319/8。原実行コードSHA-256 7677587541d01051124d3eeb003dc78520b753fb2c961019b564ac0f191b3a0d、PID6、CPU5.58004秒、壁5.58169秒。区間命令テキストのSHA-256 0fd10cf0ec29a69c9aea9a4909bfeb04e29a2b603078c0ea6040290775273c4c。
- Native KickMix 1.0.0 独立65,536件、rng1453／シミュレータ175。実行paid 1391.4186553955078→1391.3407135009766、データ・作業線・相対位相差0。標本のSHA-256 f0fd11ccabbb937a690cfc78394e0d9dd97d945f778ac78146901fe6939de8e4、原実行コード 59ea05d3bf8f0d405874652088e9be770c3e61fa68afce1bc4c67c8719ddc165、PID12、壁1.44125秒。本段は全域比較・公式の代わりではない。
- 公式 `verify_submission_invsqrt.py` SHA-256 ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a。従来の分割ラッパー d11_certify.py 署名 e33ade6e8ce0de28c8828544fb98dacd9b26e735fd5b7aedc23ebaeb18557c0e、`nice -n 17 python -Bu d11_certify.py CHILD.kmb VERIFIER_DIR --shots 64 --batch 5376 --workers 4 --salts default notebook`。notebook中に接続が途切れたため、元ジョブ終了と候補・公式・salt・batchの一致を確認後、同一コマンド末尾 `--salts notebook` で206/583の記録から未完377分割を再開した。先頭分割は集計に加えず照合のみ。defaultの再実行なし。

各salt 583/583、200,540,928ショット、計401,081,856。いずれも最悪 x=716、誤差比0.9985689384124458、rotation_eps=3.034714522048628e-13。defaultの分割計測299.32秒、notebookは中断前に206件を保全し、再開後377件206.83秒。統計は同じ実KMBから、費用差の採否は期待と両saltの実測を区別した。

|salt|判定|実測paid|実測費用|集計原票SHA-256|
|---|---|---:|---:|---|
|default|PASS|1391.3443979924139|58632.66881876461|eb00aa9e03e45c70f035646aaaaeec2c9cb7552d72ee5f3204277b77b516870f|
|notebook|PASS|1391.3434139588703|58632.63084409243|5e70d1c40cbdb27a45354980e5aae28fbbd50c93971eeb7aca166d740e5527fa|

## 5. 再生成・全域チェック用の独立コード

KickMix 1.0.0、Python 3.12.16、NumPy 2.3.5。下記を verify_d553.py に保存して `OPENBLAS_NUM_THREADS=1 nice -n17 python -Bu verify_d553.py D386.kmb D553.kmb`。出力先は**新規パス**。全体コードSHA-256 808d481f389e44a2962152d84cf6b40318d07570c9665e1c9e734552ee742d22。別々の生成器の出力はバイト一致。辞書で符号係数のXORを取り、HMR名の再使用は発火集合が互いに素であるときだけ許す。期待値は積の指示関数の実数多項式による厳密和。公式の採点・両salt試験はこのコードとは別。

```python
from pathlib import Path
import hashlib,sys,tempfile
import kickmix as km
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def recipe(d):
 early=[(5,8),(8,10),(8,12),(8,33)]
 late=[(12,),(33,),(7,),(14,),(5,6),(5,10),(5,11),(5,12),(5,26),(5,33),(5,35),(5,31),(5,7),(5,8),(6,20),(6,26),(6,33),(6,35),(6,31),(6,7),(6,23),(10,26),(10,35),(10,31),(10,8),(12,20),(12,26),(12,33),(12,35),(12,31)]
 def parity(C):
  flip='BIT_INVERT b2010 if b474'
  return [flip,'PUSH_CONDITION if b2010']+[('Z' if len(t)==1 else 'CZ')+''.join(f' q{u}' for u in t) for t in C]+['POP_CONDITION',flip]
 assert d[33564]=='POP_CONDITION' and d[33528]=='HMR q9 b2010'
 assert d[33748:33762]==d[38109:38123]
 assert d[34507:34510]==['BIT_INVERT b2010 if b474','BIT_INVERT b2010','PUSH_CONDITION if b2010']
 assert d[34619]=='POP_CONDITION' and d[34764]=='POP_CONDITION' and d[34765]=='HMR q7 b2021'
 on=['BIT_INVERT b2032']
 return parity(early)+d[33565:33748]+on+d[33762:34507]+d[34510:34619]+d[34764:34765]+parity(late)+d[34765:38109]+on

P,D=map(Path,sys.argv[1:3])
assert sha(P)=='718d502a62d9e41dd51c332e5b48018690d6fc856d946b9376dcd47f9b4bf883'
def decode(f):
 with tempfile.TemporaryDirectory() as d:
  k=Path(d)/'r.kmx';km.Circuit.from_file(str(f)).to_file(str(k),format='kmx')
  return ['']+k.read_text().splitlines()
d=decode(P)
sub=recipe(d)
out=d[1:33565]+sub+d[38123:]
assert len(sub)==4426 and not D.exists()
c=km.Circuit('\n'.join(out)+'\n')
c.to_file(str(D),format='kmb')
assert decode(D)[1:]==out
assert sha(D)=='e039347e769dfa4c62363bdcce1056e31cf54bc0c599e8f4a7d79dedf48c81cb'
print(sha(D),D.stat().st_size,len(c),c.reaction_depth(),c.operation_statistics().num_toffoli_like)
from fractions import Fraction as F
from itertools import combinations
from functools import reduce
import numpy as np
N=3133452
M=(1<<N)-1
I={0:M}
x=np.arange(1,N+1,dtype=np.uint32)
def var(j):
 return {0:int.from_bytes(np.packbits(((x>>j)&1).astype(np.uint8),bitorder='little').tobytes(),'little')}
def add(a,b):
 c=a.copy()
 for k,v in b.items():
  z=c.get(k,0)^v
  if z:c[k]=z
  else:c.pop(k,None)
 return c
def mul(a,b):
 if a==I:return b
 if b==I:return a
 c={}
 for i,v in a.items():
  for j,w in b.items():
   k=i|j;z=c.get(k,0)^(v&w)
   if z:c[k]=z
   else:c.pop(k,None)
 return c
def prob(g):
 # Real multilinear polynomial for XOR(t in g)
 z={}
 for u,v in g.items():
  assert v==M
  for w,c in list(z.items()):z[w|u]=z.get(w|u,0)-2*c
  z[u]=z.get(u,0)+1
 return sum(F(c,1<<w.bit_count())for w,c in z.items())
def sim(seq,state=None):
 if state is None:q,b,V=[var(i)for i in range(22)]+[{}]*14,[{}]*6112,{}
 else:q,b,V=[p.copy()for p in state[:3]]
 h=I;st=[];s={};price=F(0)
 for line in seq:
  op,*p=line.split()
  if op in ['REGISTER','APPEND_TO_REGISTER']:continue
  if op=='POP_CONDITION':h=st.pop();continue
  g=h
  if 'if' in p:g=mul(h,b[int(p[-1][1:])]);p=p[:-2]
  if op=='PUSH_CONDITION':st.append(h);h=g;continue
  if op=='Z_POW':assert state is None;continue
  a=[int(i[1:]) for i in p]
  t=a[-1] if a else None
  if state is not None and op in ['CCX','CSWAP','CCZ']:price+=prob(g)
  if op=='BIT_INVERT':b[t]=add(b[t],g)
  elif op=='HMR':
   j=a[0];r={1<<t:M}
   assert not mul(V.get(t,{}),g)
   V[t]=add(V.get(t,{}),g)
   if state is not None:s=add(s,mul(g,mul(r,q[j])))
   q[j]=mul(add(g,I),q[j])
   b[t]=add(mul(add(g,I),b[t]),mul(g,r))
  elif op in ['X','CX','CCX']:q[t]=add(q[t],reduce(mul,[q[j]for j in a[:-1]],g))
  elif op in ['SWAP','CSWAP']:
   j=a[-2];e=mul(add(q[j],q[t]),g)
   if op=='CSWAP':e=mul(e,q[a[0]])
   q[j]=add(q[j],e);q[t]=add(q[t],e)
  else:
   assert op in ['NEG','Z','CZ','CCZ']
   if state is not None:s=add(s,reduce(mul,[q[j]for j in a],g))
 assert not st and h==I
 return q,b,V,s,price
head=sim(d[1:33565])
r=sim(d[33565:38123],head)
t=sim(sub,head)
assert r[:2]==t[:2] and r[3]==t[3]
assert (r[4],t[4])==(F(1279,32),F(319,8))
print('36+6112, phase OK', r[4], t[4], 'saving',r[4]-t[4])
```
