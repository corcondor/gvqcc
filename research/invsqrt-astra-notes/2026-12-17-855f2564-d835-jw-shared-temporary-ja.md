# D835　Jと後のWを共通因子で作る。4線の加算を3線にして1積を通す

2026-12-17 JST。KMXの宣言込み1始まり。番号は [D553](https://github.com/corcondor/gvqcc/commit/b217c5a57d24f1f1bc5c47665d91b591e479ce0d) に固定。記号 + はXOR、積はAND。HMRの生コインを区間の入口で先読みしない。

**全体：期待実行 1391.34375 → 1391.33984375 paid (−1/256)、期待費用 58632.643456 → 58632.502831 (−0.140625)。公式2 saltともPASS。1390未満は未達。** 幅36Q、一般角33、期待6T、古典6112bit不変。命令45055→45898、静的paid 1496→1520、反応深さ1320→1344。深さ・サイズは改善していない。リーダーボードへの提出なし。

## なぜ別の式が要ったか

[4積を残しOの補正を3有料に変える試み](https://github.com/corcondor/gvqcc/commit/4dc1acd798bc9cac90a2ce790d0998cc480167f0)は、固定した9線と148の測定種に対して五次・四次の必要条件で落ちた。今回の変更はOの補正を削ることではない。L22331–22622の4積の一つを、間の加算を越えてL22978–23015でも使う。

[Soeken §II (3)–(4)](https://arxiv.org/pdf/2005.01778)の積＋アフィン形式、[KickMix §II.1 (1)](https://arxiv.org/html/2610.23832v2#S2.SS1)の測定符号、[Kornerupほか §2.3](https://arxiv.org/html/2110.08973v3#S2.SS3)の一時変数の後始末を基にした。時刻と保持座標を分ける着眼は[ATG §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6108-L6145)。以下の具体的なブール商空間の判定は本実験で導出したもので、これらの原著からの引用定理ではない。

D553 L22331直前、(b,c,e,h,r,O)=(q34,q21,q18,q1,q27,q14)、q7,q9,q15,q30=0。前段が q9 に作る J と、次のマスク加算の後に q15 に書く W が契約で、古い p,q,v,w や Pj そのものの保存は契約ではない。

```
親:
L22334 p=h(1+O+b+e)
L22374 q=(1+O+b+e+c)(p+e+h)
L22434 v=(r+b+e+h+O+p+q)(1+b+c+e+h+O+q)
L22499 w=(O+b)(p+b+c+e)
J=1+b+c+O+p+q+v+w
L22984 Pj=(h+J)(c+r+J)
L23002 W=1+h+J+(e+J)(c+h+Pj)

子:
T=(h+e)(c+e+r)                   -> q15
P=c(h+e+r+T)                      -> q30
V=(b+c+r+O+P)(c+r+T)             -> q7
J=(c+e+h+O)(c+r+P+V)+1+e+h+T+P+V -> q9
W=1+h+e+(e+J)(r+T)               -> q15（この時点で T は q14）
```

Wの変形はブール冪等性で全域の恒等式。Jは全立方体の恒等式ではない。上記6変数を下位から詰めた到達集合は 47 点、支持マスク 0xf1ef77fe1f39ddbf、J=1 マスク 0x01e070e600381c33。両式の差は到達しない 9,13,18,30,32,43,57,58 にある。したがってこの置換を任意の別入口には移せない。

## 何を測り、どの時点で払ったか

L22331–22622の古い符号を実生存16線の Z,CZ 型二次空間で割り、消せない係数の階数4。残る組合せのうち、後段Pjを読んでいた符号をWとTの生存時に移せないものがさらに階数1。具体的な履歴条件は下記。これは配置を固定した場合の商で、回路一般の下界ではない。

```
b534 = b1180 = b2714 = b474 + b466 + b467
b2713 = 0
b1179 = b474
b338 = b2147
```

最後の式は、q30を早期解放する今回の3線加算で選ぶ経路の条件。全てL22331以前に確定した独立コインの6本の独立な等式で、確率1/64。補集合は旧回路。b6105は反転と条件付き入れ子で作って戻す。新V,PはそれぞれHMR b1763,b1764と逆向きの二次補正で消す。Oの測定L22623とb5997の確定L22624は保つ。

- b5997=1：TをHMR b6106と二次補正で消し、使わない古典bitを0へ戻して旧L22625以降と同じ。
- b5997=0：Tをq15→q14へ移して残す。旧 q30 のC1はC2を作った後、L22940–43のHMRと補正を前に移して解放し、C3の宛先にする。C2のHMR b1273後に C2=b·q20 + (q7+(q16+q7)q12)(1+q20) を払うため条件付きCCZが一つ増える。Wは2積→1積、遅延位相はb474で9個のZ/CZ、最後にTをHMR b1765と二次補正で消す。

従って有効枝内で 1/2×(1−1/2)=1/4 の期待差。実命令からも13→51/4。全体で 1/64×1/4=1/256。符号払いとC3の物理宛先を含む。D834の試作は条件スタックの閉じ忘れがあり採用せず、D835で修正。

## 原票と再生方法

親 SHA-256 `e039347e769dfa4c62363bdcce1056e31cf54bc0c599e8f4a7d79dedf48c81cb`。D835 474003 bytes、SHA-256 `855f256460814960ae3aa1e7f36d35190ad9fab8b169045ce0713eb34a8e71f8`。Python 3.12.16、NumPy 2.3.5、kickmix 1.0.0。本構成は原生成器 c9c21492e160f6d81b84597ced004bc86d64129e40d916fa24634e3d4d066bc0 と下の短い再生コードのKMBをバイト比較して一致。原生成はCPU 6.154秒/経過6.201秒。別実装 verify_d835.py は区間外一致、ガードを作る古典命令、枝内部36線・古典6112bit・全3,133,452入力の符号を形式HMR変数のANFで比較。枝選択多項式438項、符号係数14対14で差ゼロ。角度回転は区間外のみ。Lean証明ではない。

固定65536件の補助検査（入力パネルSHA f0fd11ccabbb937a690cfc78394e0d9dd97d945f778ac78146901fe6939de8e4、入力rng1453、native seed175）でデータ・スクラッチ・位相差0。小パネルのpaid実測は親1391.3407135、子1391.3503723で逆順。これを期待差の根拠にしない。

公式配布 verify_submission_invsqrt.py SHA-256 ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a。ProblemSpecInvSqrt.for_n_p(10,shots_per_x=64)、salt '' と 'notebook'、batch_size=5376。4ワーカー・低優先度、実行中断に備え回路SHA/検証器SHA/salt/件数でバッチ結果を保持、完了583件を元順序で集計。2026-12-17 UTC 00:02–00:10、default 258.21秒 notebook 258.42秒。各200,540,928 shots、各最悪 x=716、許容比 0.9985689384124458。[採点式 KickMix §III.1.3](https://arxiv.org/html/2610.23832v2#S3.SS1.SSS3)。

|salt|実行paid|費用|判定|結果JSON SHA-256|
|---|---:|---:|---|---|
|default|1391.3396880211903|58632.49916770964|PASS|fd00652527e7ccf5eaaa3b6f09587556f80878fc3e91bd9a6d748ed1407dfefe|
|notebook|1391.340266481663|58632.51828537325|PASS|b38f50bebd9e1d154853c756432fbcfc330e089167bbe7fdf4172973bf436f3e|

次は「二次空間で割った前半と後半が別々に無料」という仮定と、b338=b2147の加算限定を外す。同じ親から別の子を作る場合はD835の利得と加算しない。

```sh
python -Bu recipe835.py strict_d553.kmb strict_d835.kmb
python -Bu verify_d835.py strict_d553.kmb strict_d835.kmb
```

### recipe835.py
```python
from pathlib import Path
import sys,hashlib
import kickmix as km
srcname,name=sys.argv[1:3]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert sha(srcname)=='e039347e769dfa4c62363bdcce1056e31cf54bc0c599e8f4a7d79dedf48c81cb'
assert not Path(name).exists()
d=['']+str(km.Circuit.from_file(srcname)).splitlines()
def push(k,S):return [f'PUSH_CONDITION if b{k}']+S+['POP_CONDITION'] if S else []
def inv(k,j=None):return f'BIT_INVERT b{k}'+(''if j is None else f' if b{j}')
def wire(i):return f'q{i}'
def cx(i,j):return f'CX q{i} q{j}'
def trans(t,s):return [cx(x,t) for x in s]
def cc(i,j,k):return f'CCX q{i} q{j} q{k}'
def hmr(i,k):return f'HMR q{i} b{k}'
def prod(i,S,j,V,k,sign=False):
 u=trans(i,S)+trans(j,V)
 return u+[('CZ q%d q%d'%(i,j))if sign else cc(i,j,k)]+u[::-1]
def emit(t):
 return ['NEG','Z','CZ'][len(t)]+''.join(' q'+str(j)for j in t)
Tgate=prod(1,[18],21,[18,27],15)
Pgate=prod(21,[],1,[18,27,15],30)
Vgate=prod(34,[21,27,14,30],27,[21,15],7)
Jgate=prod(1,[21,18,14],27,[21,30,7],9)+['X q9']+trans(9,[18,1,15,30,7])
E=Tgate+Pgate+Vgate+Jgate
Wgate=prod(18,[9],27,[14],15)+['X q15']+trans(15,[1,18])
def phrases(rows):
 result=[]
 for row in rows.splitlines():
  tag,*terms=row.split()
  result+=push(int(tag),[emit([] if m=='_' else list(map(int,m.split(',')))) for m in terms])
 return result
earlyg=phrases("""2711 1,18 1,21 1,27 18,34 18,14 18,30 21,27 27,30
474 _ 1 21 27 34 30 15 9 1,27 1,14 1,30 18,21 21,34 21,14 21,9 27,9 34,9 14,16 14,5 14,10 9,16
466 18 14 30 9 1,21 1,34 1,14 1,30 1,15 18,21 18,34 18,14 18,7 18,9 21,34 27,30 27,7 27,9 34,30 14,30 9,16
467 1 18 34 30 1,34 1,30 1,15 1,9 18,21 18,14 18,7 21,14 27,14 27,30 34,30 34,7 14,30 9,16
536 14
535 1 30 15 9 1,18 1,34 1,14 1,30 1,15 1,9 18,30 21,27 27,30 14,30
514 14 34,14 14,5 14,10
512 18,14 27,14""")
lateg=phrases("474 21 21,18 21,1 21,15 18,27 18,14 18,15 1,9 27,9")
con={534:[474,466,467],1180:[474,466,467],2713:[],2714:[474,466,467],1179:[474],338:[2147]}
def cancel(ops,reg,coin):
 return [hmr(reg,coin)]+push(coin,[s if not s.startswith('CCX ')else 'CZ '+' '.join(s.split()[1:3])for s in ops])
def tau(S):return [s.replace('q14','q30')for s in S]
earlycode=E+earlyg+cancel(Vgate,7,1763)+cancel(Pgate,30,1764)+d[22623:22625]
b1=cancel(Tgate,15,6106)+[inv(6106,6106)]+d[22625:23016]
# W retained as T, reassign #14->#30, uncompute C1 early
b0=['SWAP q15 q14']+d[22804:22841]+d[22860:22864]+[cx(30,34)]+d[22940:22944]+tau(d[22841:22860])+[d[22864]]+tau(d[22921:22936])+[hmr(15,1273)]
b0+=push(1273,['CZ q34 q20','Z q7','CZ q7 q20','CX q7 q16','X q20','CCZ q16 q12 q20','X q20','CX q7 q16'])
b0+=['POP_CONDITION']+d[22945:22978]+Wgate+lateg+cancel(Tgate,14,1765)
alt=earlycode+push(5997,b1)+[inv(5997)]+push(5997,b0)+[inv(5997)]
condition=[inv(6105)]
for i,js in list(con.items())[::-1]:
 flips=[inv(i,j)for j in js]+[inv(i)]
 condition=flips+push(i,condition)+flips[::-1]
src=d[22331:23016]
recipe=condition+push(6105,alt)+[inv(6105)]+push(6105,src)+[inv(6105)]+condition
print('combined gain',1/256,len(recipe),len(alt))
yy=km.Circuit('\n'.join(d[1:22331]+recipe+d[23016:])+'\n')
print(yy.reaction_depth(),yy.num_qubits,yy.num_bits,yy.operation_statistics().num_toffoli_like,len(yy))

yy.to_file(name,format='kmb')
assert sha(name)=='855f256460814960ae3aa1e7f36d35190ad9fab8b169045ce0713eb34a8e71f8'
print(sha(name))
```

### verify_d835.py
```python
from pathlib import Path
import hashlib,sys,tempfile
import kickmix as km
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

P,D=map(Path,sys.argv[1:3])
assert sha(P)=='e039347e769dfa4c62363bdcce1056e31cf54bc0c599e8f4a7d79dedf48c81cb'
assert sha(D)=='855f256460814960ae3aa1e7f36d35190ad9fab8b169045ce0713eb34a8e71f8'
def decode(f):
 with tempfile.TemporaryDirectory() as d:
  k=Path(d)/'r.kmx';km.Circuit.from_file(str(f)).to_file(str(k),format='kmx')
  return ['']+k.read_text().splitlines()
d=decode(P)

new=decode(D)
i=22331;e=23016
assert d[:i]==new[:i] and d[e:]==new[e+len(new)-len(d):]
old=d[i:e];k=new[i:e+len(new)-len(d)]
assert all('Z_POW'not in w for w in old+k)
p=k.index('PUSH_CONDITION if b6105');ctrl=k[:p]
assert ctrl==k[-p:]
assert all(w.split()[0]in {'BIT_INVERT','PUSH_CONDITION','POP_CONDITION'}for w in ctrl)
t=k[p:-p]
assert t[0]=='PUSH_CONDITION if b6105' and t[-2:]==['POP_CONDITION','BIT_INVERT b6105']
u=t.index('BIT_INVERT b6105')
assert t[u-1:u+2]==['POP_CONDITION','BIT_INVERT b6105','PUSH_CONDITION if b6105']
assert t[u+2:-2]==old
alt=t[1:u-1]
assert all('b6105'not in w for w in old+alt)
print('split',len(ctrl),len(alt),len(old),len(k))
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

head=sim(d[1:i])
mapping={534:[474,466,467],1180:[474,466,467],2713:[],2714:[474,466,467],1179:[474],338:[2147]}
pre=sim(ctrl,head)
assert pre[0]==head[0] and not head[1][6105] and not pre[3] and not pre[4]
assert all(x==y for j,(x,y)in enumerate(zip(head[1],pre[1]))if j!=6105)
S=I
bb=head[1][:]
keys=set(mapping).union(*(set(v)for v in mapping.values()))
for j in keys:assert bb[j]=={1<<j:M}
for j,row in mapping.items():
 vv=reduce(add,[bb[t]for t in row],{})
 S=mul(S,add(I,add(bb[j],vv)));bb[j]=vv
assert S==pre[1][6105]
for line in old+alt:
 w=line.split()
 if w[0]=='BIT_INVERT':assert int(w[1][1:])not in keys
 if w[0]=='HMR':assert int(w[2][1:])not in keys
A=(head[0],bb,head[2])
r=sim(old,A);t=sim(alt,A)
assert r[:2]==t[:2] and r[3]==t[3]
assert (r[4],t[4])==(F(13),F(51,4))
print("all data+phase+classical equal",N,len(S),len(r[3]),len(t[3]),r[4],t[4],(r[4]-t[4])/2**len(mapping))

```
