# D836–841　先に返す桁を変え、前後の位相を同時に払う

2026-12-17 JST。実配線の親は [D553](https://github.com/corcondor/gvqcc/commit/b217c5a57d24f1f1bc5c47665d91b591e479ce0d)、宣言込み1始まり、PCはすべて変更前を示す。[D835](https://github.com/corcondor/gvqcc/commit/72b6d61904f15940548fd0e4a7603e14623d1a89) の同一区間を再構成した別の子。差は重ねない。+ は XOR。

**全体：D553比 1391.34375→1391.3125 paid (−1/32)、58632.643456→58631.518456 (−1.125)。D835比 −7/256 paid、−0.984375。36Q、33一般角、期待6T、6112古典bit。命令45982、静的paid 1524、反応深さ1345。1390未満は未達。** 提出なし。

## 1. 借りる線と返済に使う時刻

[Soeken §II (3)–(4)](https://arxiv.org/pdf/2005.01778)の積＋アフィン形式、[KickMix §II.1 (1)](https://arxiv.org/html/2610.23832v2#S2.SS1)の測定符号、[Kornerupほか §2.3](https://arxiv.org/html/2110.08973v3#S2.SS3)の一時変数の後始末を基にした。時刻と保持座標を分ける着眼は[ATG §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6108-L6145)。以下の具体的なブール商空間の判定は本実験で導出したもので、これらの原著からの引用定理ではない。

- D835 ではL22940–43で返すはずのC1=q30を早く消し、C3をq30へ上書きした。このため b338=b2147 に限定した。D836では、C1を計算した後に **C0=q7 の最終読出し** を確認し、L22945–58をL22841の直前に移した。C3の書込先をq14からq7に変更。Tはq14に置ける。親の一時反転を含む時点で、C1の符号を (q10+q35·q33)(1+q12)+q16·q12 として清算する。b1281またはb1286確定後にZ,CZと1個の条件付CCZを配置。複数の配置PCはガードが異なり、合計の期待追加は1/2。
- D837–838ではWを1積で書ける荷物Tを先に作り、その上にP,V,Jの3積を置く。候補因子のマスクは (1,b,c,e,h,r,O) の下位から数え、(24,44) と (28,40)。平面を固定してJまで通るラベルは 510,132 件。これは上記の積形式内での数、同値類全体の数ではない。
- D839–840では前段Eの符号と後段Lの符号を別々に無償化する契約を外した。全入力の到達射影2,325点上で、同じ履歴の **E+L** が実在の前段と後段の各Z/CZ列の和に入るかで判定。時間を跨ぐ積は許さない。前後別の最良単一候補は256/8192、同時に払うと1024/8192に増えた。これは採用する分岐の数で、実行時間の4倍速化ではない。

## 2. D841 採用式

L22331直前に (b,c,e,h,r,O)=(q34,q21,q18,q1,q27,q14)、q7,q9,q15,q30=0。47点の到達集合と元のJ,Wの式は [D835の記録](https://github.com/corcondor/gvqcc/blob/72b6d61904f15940548fd0e4a7603e14623d1a89/research/invsqrt-astra-notes/2026-12-17-855f2564-d835-jw-shared-temporary-ja.md) に固定。

```
T=(h+e)(c+e+r)                   -> q15
P=b(e+O+T)                       -> q30
V=(c+e+r+O)(e+h+P)               -> q7
J=(c+e+h+O)(c+e+h+P+V)+1+r+T+P+V -> q9
W=1+h+e+(e+J)(r+T)               -> q15（Tはこの時点でq14）
```

符号の係数軸は b534,1180,2713,2714,2711,1179,474,466,467,536,535,514,512 の順。前後の同時ゼロ化条件の核の基底マスクは [11,16,32,64,128,256,512,1024,2048,4096]。従って b534=b1180=b2714 かつ b2713=0 が条件で、L22331までに全て確定、独立3条件。b6105でこの条件を作って戻す。補集合は親。V,PはHMR b1763,b1764と逆CZで清算。L22623–24のHMR q14 b1262・BIT_INVERT b5997 if b1262 は元の順。

b5997=0 でのみTを残してWを1積にし、前述のC1清算で1/2を支払う。b5997=1ではTをHMR b6106と二次位相で消してb6106を0へ戻し、親のPj計算を残す。この場合も共通の遅延位相から二重払いを除くため、Pjに関する旧L22985–95とL23010は外し、b5997に掛かるL23006/7は残す。枝内実行値は53/4→13、差1/4、全体1/8×1/4=1/32。

## 3. 再生・検証原票

Python 3.12.16、NumPy 2.3.5、kickmix 1.0.0。元生成器 SHA-256 a684c468230b5ae3664074f1930aa920ed0afb7864fb6679063eeb65a9af1ffc (CPU 2.189秒、経過2.226秒)。下記の短い再生コード SHA-256 04ab1dda97ebabb81cf764280dc46a52c6fe52b889fe9fc1acbdf5e25c078d23。親 `e039347e769dfa4c62363bdcce1056e31cf54bc0c599e8f4a7d79dedf48c81cb`、子474607 bytes `f3a9e98195c63dd6fa0a93cccf963651a8ff667f8523fcadb9baf293414f7da7`。別実装検証器 SHA-256 184be10be8f537eb9561c9e0e6df73fb62aaf5bcf4961af01ae44452f46533b6、検証出力 0b23a51c2c9edb98850474c68e1b6effdaee32f9cc144bf0e9f2bd156e6e3620。全3,133,452入力×形式HMR全履歴、36線・6112古典bit・相対符号のANF係数17対17一致、置換区間に角回転なし。Lean証明ではない。固定補助65536件（入力rng1453、実行seed175、パネルSHA f0fd11ccabbb937a690cfc78394e0d9dd97d945f778ac78146901fe6939de8e4）でデータ・作業線・位相の誤り0、実測1391.3153839111328 paid。

[採点式 KickMix §III.1.3](https://arxiv.org/html/2610.23832v2#S3.SS1.SSS3)。公式配布 verify_submission_invsqrt.py SHA-256 ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a、ProblemSpecInvSqrt.for_n_p(10,shots_per_x=64)、salt '' と 'notebook'、batch_size=5376、4ワーカー各583/583、計401,081,856 shots、両salt最悪x=716、許容比0.9985689384124458。

|salt|実行paid|費用|判定|経過秒|結果JSON SHA-256|
|---|---:|---:|---|---:|---|
|default|1391.3126797239115|58631.526314038594|PASS|255.34|5aa1581c0878180087624f58f9b3bb534902bdc4e7f7c1683710cfbc3fd5b4c4|
|notebook|1391.312958569734|58631.53277171291|PASS|254.72|e5fea932d3f6020c107adfdd76a70304abfeacb7adbff1098f349a2ccf1a6a0c|

次の変更条件：b1180確定前の積を符号に利用し、b1180の二結果に同じ先払いを課す。b5997=1のときにもTを保持するには、最終積の個別値を残さずその位相観測を直接書く。

```sh
python -Bu recipe841.py strict_d553.kmb strict_d841.kmb
python -Bu verify_d841.py strict_d553.kmb strict_d841.kmb
```

### recipe841.py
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
Pgate=prod(34,[],18,[14,15],30)
Vgate=prod(21,[18,27,14],1,[18,30],7)
Jgate=prod(14,[21,18,1],7,[21,18,1,30],9)+['X q9']+trans(9,[27,15,30,7])
E=Tgate+Pgate+Vgate+Jgate
Wgate=prod(18,[9],27,[14],15)+['X q15']+trans(15,[1,18])
def phrases(rows):
 result=[]
 for row in rows.splitlines():
  tag,*terms=row.split()
  result+=push(int(tag),[emit([] if m=='_' else list(map(int,m.split(',')))) for m in terms])
 return result
earlyg=phrases("""2714 14 30 15 1,21 1,9 18,21 18,9 21,27 21,34 21,14 21,9 27,34 27,9 34,14 14,15 30,9 15,9 9,16
2711 18 21 15 7 1,21 1,27 1,14 1,30 18,34 18,30 21,15 21,7 27,9 30,9 15,9
1179 18 34 14 30 1,18 1,21 1,27 1,14 1,30 1,15 1,9 18,21 18,9 21,27 21,14 21,15 21,7 21,9 27,14 34,14 34,7 15,9
474 _ 1 18 21 27 9 1,21 1,30 1,15 1,9 21,27 21,14 21,7 21,9 27,34 27,14 34,7 34,9 14,15 14,16 14,5 14,10 30,9 15,9
466 18 27 34 14 30 15 9 1,18 1,21 1,14 1,30 1,15 1,7 18,9 21,27 21,34 21,15 21,7 21,9 27,30 34,14 34,9 14,15
467 1 30 15 1,21 1,7 1,9 18,21 21,27 21,14 21,7 21,9 34,9 30,9 15,9
536 14
535 _ 18 21 27 15 7 1,18 1,34 1,30 1,15 18,14 18,30 18,9 21,27 21,7 21,9 27,9 30,9 15,9
514 14 34,14 14,5 14,10
512 18,14 27,14""")
lateg=phrases("""2714 15,1 15,18 15,34
2711 15,1 15,18 15,21
1179 15,1 15,34
474 15,18
466 15,1 15,34
467 15,1 15,34
535 15,1 15,18""")
con={534:[2714],1180:[2714],2713:[]}
def cancel(ops,reg,coin):
 return [hmr(reg,coin)]+push(coin,[s if not s.startswith('CCX ')else 'CZ '+' '.join(s.split()[1:3])for s in ops])
def tau(S):return [s.replace('q14','q30')for s in S]
earlycode=E+earlyg+cancel(Vgate,7,1763)+cancel(Pgate,30,1764)+d[22623:22625]
b1=cancel(Tgate,15,6106)+[inv(6106,6106)]+d[22625:22985]+d[22996:23010]+d[23011:23016]+lateg
# early loss C0, use q7 as C3. C1 demands a CCZ when its HMR=1.
def subst(t):return [v.replace('q14','q7')for v in t]
def pay(k):return push(k,['Z q10','CZ q16 q12','CZ q12 q10','X q12','CCZ q35 q33 q12','X q12'])
b0=['SWAP q15 q14']+d[22804:22841]+d[22945:22959]+subst(d[22841:22897])+pay(1281)
b0+=d[22902:22915]+pay(1286)+subst(d[22920:22941])+pay(1281)+d[22944:22945]+d[22959:22978]
b0+=Wgate+lateg+cancel(Tgate,14,1765)
alt=earlycode+push(5997,b1)+[inv(5997)]+push(5997,b0)+[inv(5997)]
condition=[inv(6105)]
for i,js in list(con.items())[::-1]:
 flips=[inv(i,j)for j in js]+[inv(i)]
 condition=flips+push(i,condition)+flips[::-1]
src=d[22331:23016]
recipe=condition+push(6105,alt)+[inv(6105)]+push(6105,src)+[inv(6105)]+condition
print('combined gain',1/32,len(recipe),len(alt))
yy=km.Circuit('\n'.join(d[1:22331]+recipe+d[23016:])+'\n')
print(yy.reaction_depth(),yy.num_qubits,yy.num_bits,yy.operation_statistics().num_toffoli_like,len(yy))

yy.to_file(name,format='kmb')
assert sha(name)=='f3a9e98195c63dd6fa0a93cccf963651a8ff667f8523fcadb9baf293414f7da7'
print(sha(name))
```

### verify_d841.py
```python
from pathlib import Path
import hashlib,sys,tempfile
import kickmix as km
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

P,D=map(Path,sys.argv[1:3])
assert sha(P)=='e039347e769dfa4c62363bdcce1056e31cf54bc0c599e8f4a7d79dedf48c81cb'
assert sha(D)=='f3a9e98195c63dd6fa0a93cccf963651a8ff667f8523fcadb9baf293414f7da7'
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
mapping={534:[2714],1180:[2714],2713:[]}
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
assert (r[4],t[4])==(F(53,4),F(13))
print("all data+phase+classical equal",N,len(S),len(r[3]),len(t[3]),r[4],t[4],(r[4]-t[4])/2**len(mapping))

```
