# InvSqrt36 D991–D1006｜消える積を持ち越し、測定符号が見える断面だけで因子を置き換える

**採用。** 36Q・33一般角・期待6Tのまま、期待実行paid **1390.84375 → 1390.78125**、期待費用 **58614.643456 → 58612.393456**。両saltとも全域64ショット PASS。1,390未満にはあと0.78125を超える純減が必要。提出を示す数値ではない。

|版|KMB SHA-256|bytes|命令|反応深さ|静的paid|
|--|--|--:|--:|--:|--:|
|親 D851|`22b8439f7f9051f9098863e544591e3437f1f27f87ef5dac3960a84f4af0ee68`|485039|47494|1346|1519|
|子 D1006|`79f4304f2fa36b5862728885b33d0626cf79901f27de7a39bc870a8ad620ab0b`|486535|47698|1357|1527|

静的paidは +8、深さ +11、命令 +204。改善したのは**期待実行paidと実測の全回路費用**。両版の古典bit数6112。

## 1. 何を変えたか

[D851](https://github.com/corcondor/gvqcc/commit/41ccc2a67b485db28e8cc09b3f3bf72f448433c3)が生成した積を得た線q14を、測定でただちに空けるのをやめた。前例は[D127b](https://github.com/corcondor/gvqcc/blob/ed6f4b198e284cbd68d5634d3c46f615708f4072/research/invsqrt-astra-notes/2026-12-16-f5c0dfdb-d124-d127b-seeded-product-official-ja.md)の次の読取り先への書込み。今回はそのまま保持すると次の桁の生成に衝突するので、**確定した古典履歴で移送先を選び、別の積を測った直後に戻す**。同時に、当該積を使う前提で最終符号の因数分解も変える。[旧5次の形](https://github.com/corcondor/gvqcc/commit/83eb11438f165a7def20f99a06a4dac3b83934cc)や[固定返済の棄却](https://github.com/corcondor/gvqcc/commit/08fd6ec951f8672d507ce26c6589caee9716a965)と同じ辞書で費用を引き直したのではない。

- [KickMix §II.1 (1), §III.1.3](https://arxiv.org/html/2610.23832v2#S2.SS1)：測定を通過する各履歴の符号を比較し、実行費用には量子幅を掛ける。幅・回転・T期待数が不変のため、差は 36 × (−1/16)。
- [Kornerup–Sadun–Soloveichik §2.3](https://arxiv.org/html/2110.08973v3#S2.SS3)：測定でデータが消えても測定ビットに掛かる符号は残る。ここでは測定ビットb1381の三次項の返済が実際に必要。
- [Soeken §II (3)–(4)](https://arxiv.org/pdf/2005.01778)：AND入力に先行ゲートのXORを許す。ここではさらに到達集合に制限した終端符号と、実線の寿命を追加した。
- [Arithmetic Tensor Geometry §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6108-L6145)：必要なラベルをどの座標で受け渡すか、という設計着想だけを使った。論文の幾何学的費用はゲート費でない。[PR #652 の履歴補題](https://github.com/corcondor/gvqcc/blob/fe718208437bf78b64b3d25756a9064e21b6c610/research/invsqrt_joint_measurement_syndrome/JointSyndrome.lean)のような独立の履歴変換は今回不要。以下は計算機による等価確認で、Lean形式証明ではない。

## 2. 実PCと移送契約

行は親D851をKickMix 1.0.0でKMXに展開し、宣言込みの1始まり。+はXOR、乗算はAND。ガード g=(1+b325)(1+b331) は L7386 HMR q21 b325 と L7479 HMR q27 b331 で既に確定する。親で未使用の b1766 に g を可逆に書き、末尾で戻す。量子データの条件を測ったことにはしない。

|親の位置|g=1 の子での配置|保つべき観測|
|--|--|--|
|L25221–25230 HMR q14 b1765 と返済|q14に T を保持し、この10命令を後ろへ|b1765 の外部読取りなし。g=0 では従来位置のまま|
|L26389 CCX q16 q8 q14 の直前|SWAP q14 q23 で T を退避|g=1 では q23=0。L26396 の条件付き HMR q23 は不発|
|L26458 HMR q15 b1354、L26462 CX q14 q9 if b1354、L26463 HMR q14 b1768|q9に R0 を残し、q14を親と同様に清算|L26471 の直前に逆SWAP。q14=T、q23=0|
|L26471–26603|b1354=1 だけで新しい符号合成|b1354=0 のときも保持した T を未清算にしない|
|L26603の直後|保留した L25221–25230 を実行|後で b1766 を元に戻す。L26609 から親と同じ|

## 3. 全域一致を課さない場所と、全域一致させる場所

親L26472時点の座標を

```
(a,b,c,e,h,r,x8,x12,x20,x26,x35)=(q16,q34,q21,q18,q1,q27,q8,q12,q20,q26,q35)
T=(e+h)(c+e+r)                 R0=(x8+x35)(x20+x35)
V=eh         A0=(x26+a)(x12+a)         U=(c+e)(h+e+r)
F=A0+V
Z(s)=R0+(x8+h)(a+h+s)+x26+a
Y(s)=(x20+h+x26) Z(s)+1+h+a
D(s)=(1+x35) Y(s)
L=V+(a+b)(h+a+b+e+D(F))
W=1+h+e+Vr+U(h+V+(h+e+b)(L+e+h+a))
```

と置く。W は L26458 の測定直前の q15。D(F) の係数は H=U(h+e+b)(a+b)。F が違っても W の差は正確に

```
H (1+x35) (x20+h+x26) (x8+h) (F+J)
```

になる。ゆえに最後の積 F+J 以外が1のときだけ F=J を要求できる。親で b1354 だけ1、他の生測定0とした具体例を全入力で作ると、上の低位順11座標に1554ラベル。H、(1+x35)、(x20+h+x26)、(x8+h) を順に課して 95 → 49 → 24 → 11 ラベル（最後の11は24,945入力）。最後のラベル番号は 58,186,329,457,486,585,614,713,742,789,917。この11点で **V=1+a+c+x20+R0**、よって

```
J=A0+1+a+c+x20+R0,       E=D(J)
```

とする。**F=J は全域では誤り**（x=2が最初、1,562,651入力で違う）。D(F)=E も x=34 が最初で191,899入力違う。差が H の外に限られるから W のためには使える。これを元の F をそのまま読み出す別箇所には使えない。特に J のHMR b1767には旧 CZ q1 q18 の代わりに NEG、Z16,21,20 と R0 のCZが必要。

7座標 (a,b,c,e,h,r,E) では120点（未到達80,82,88,90,112,114,120,122）。3有料の終端式に対して先頭の5次方向と4次剰余で絞った。7座標だけで候補5次元部分空間2667に対し4次条件まで残らず。T を加えた8座標では97155 → 520 → 8。これは探索した終端形式に限る。採用した5方向は (a,b+T,c+r,h+r,E)。次の恒等式そのものは下記で独立に再計算できる。

```
P=(c+r)(h+r)
Q=(a+c+h)(b+T+c+h+E)
W=1+b+e+h+hb+re+T(c+e)+P(b+c+e)+Q(a+E)
  +(P+b+h+r)(Q+b+r)(b+T)
```

実装は Q を先に q7 に作る。Q(a+E) の2CZを読んでから q30 の E を HMR b1382 して無料返済。q30 を P に再利用し、終端を1 CCZで書く。P のHMRは無料で戻る。Q は E 消去済みなので b1381=1 のときだけ (a+c+h)(1+x35)Y(J) に1 CCZが必要。旧8に対し新7+1/2。g と b1354 の同時発火が1/8なので、全回路で **−1/16**。一度使った T や R0 を新しい無料入力と数えない。

## 4. 検証と再現

Linux / Python 3.12.16 / NumPy 2.3.5 / KickMix 1.0.0。固定ソース：[recipe1006.py](https://github.com/corcondor/gvqcc/blob/a929f533ee7e117a5805178ca8637dfa0d9759be/research/invsqrt-astra-notes/D1006/recipe1006.py)（SHA-256 b1b9d1bad52ec5f4689fb0dd43ff48a4f111a8a9a08b5f576ae54283cf9eaaf5）、[verify_d1006.py](https://github.com/corcondor/gvqcc/blob/a929f533ee7e117a5805178ca8637dfa0d9759be/research/invsqrt-astra-notes/D1006/verify_d1006.py)（a83c227df0eb4f8953f051f212144c76ebdcb3f1f9feba0a8c82e9467e9066d2）。必要なのは照合済みの親KMBと公式検証器（環境変数 VDIR はそのディレクトリ）。未公開KMBは含めない。

```sh
export OPENBLAS_NUM_THREADS=1
nice -n17 python -Bu recipe1006.py strict_d851.kmb strict_d1006.kmb
nice -n17 python -Bu verify_d1006.py strict_d851.kmb strict_d1006.kmb
nice -n17 python -Bu witness1006.py
nice -n17 python -Bu strict_d1006fixnative.py strict_d1006.kmb strict_d851.kmb "$VDIR"
nice -n17 python -Bu d1006_certify.py strict_d1006.kmb "$VDIR" 79f4304f2fa36b5862728885b33d0626cf79901f27de7a39bc870a8ad620ab0b
```

全 3,133,452 入力をビット並列にし、4通りの (b325,b331) ごとにその他の生測定を独立な形式変数として比較。親子の変更区間には Z_POW がなく、前後の命令列は同一。出口の36線、古典6112ビット、測定発火関数、各枝71項の位相係数に差なし。相対符号だけでなくここでは定数差も0。形式等価ログSHA-256 f6995f94cf9f1597f8daeca154cd1d733e042d77a824d845b3d2208d46c25c23。

|b325,b331|親区間|子区間|
|--|--:|--:|
|0,0|27/2|53/4|
|1,0|59/4|59/4|
|0,1|115/8|115/8|
|1,1|57/4|57/4|
|平均|455/32|453/32|

補助の既定65,536ショット（rng 1453、simulator 175、入力バイトSHA-256 f0fd11ccabbb937a690cfc78394e0d9dd97d945f778ac78146901fe6939de8e4）は paid 1390.795639038086 → 1390.7641143798828、復元・補助線・位相差全0。最初の補助スクリプトはパス変数とオペランドを同じ p で上書きし子読込前に停止。オペランドを pins に改名、回路不変。修正版SHA-256 3e57cf8f0b7da13a68b4055dd901b7ede08e73075424853abc4b99aa9ec54900、結果ログ 8b961aaa4b55e2fb9e8046a69bb7eb6f33b0343a8a06f9b334a594f311c74636。測定順が異なるので同じ乱数seedなら各測定ビットが同じという主張はしない。

公式 verify_submission_invsqrt.py のSHA-256は ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a、実行ラッパー 0c6863febddf78dd24fe8d55f42cd9157ef5d9b849e2f600767a795b78ed95dc。公式の worker・入力・seed・集計はそのまま、タスク配布部だけ中断再開可能にした。batch_size=5376、並列4、各583区画。default 完了後、notebook 254区画まで保存したところで接続中断。排他ロック解放と完了記録を確認し、同じコマンドで保存済みタスクを照合して残り329区画から再開、default 再走なし。2026-12-17 03:00:13 UTC 開始、default 所要254.89秒、03:07:44 UTC 再開後 notebook 残部155.80秒。別環境の追試は空の作業先を使う。

|salt|判定・shots|実行paid|費用|最悪x・許容比|結果JSON SHA-256|
|--|--|--:|--:|--|--|
|default（空文字）|PASS 200540928|1390.7805040026542|58612.367090052154|716 / 0.9985689384124458|6b365e4008223a41f815f0599e588c25f74e19bb6e446dac60249184b2778a06|
|notebook|PASS 200540928|1390.7812074301362|58612.39330257672|716 / 0.9985689384124458|e14b37267015e76c8f1503563b749a5a59bedb13a1255247fc90a630cd5b4819|

次の前提変更は b6102 側で消す順序を替えること。g=0 の枝には q14 の途中使用があるので今回の移植ではない。まず測定符号に見えるマスク上で既存の因子を別の線に書けるかを調べる。

## 補遺：式の確認と実行器

### witness1006.py（固定履歴で式の座標を再構成。全履歴の判定は別の verify_d1006.py）

```python
import numpy as np, kickmix as km, hashlib
from itertools import combinations
from operator import xor
from functools import reduce
from pathlib import Path
N=3133452
f='strict_d851.kmb'
assert hashlib.sha256(Path(f).read_bytes()).hexdigest()=='22b8439f7f9051f9098863e544591e3437f1f27f87ef5dac3960a84f4af0ee68'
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


def show(a,b,p=lambda j,l:True):
 for j in range(a,b+1):
  if p(j,d[j]):print(j,d[j])


M=mask
keep=[25221,26389,26458,26471,26472,26483,26492,26503]
Y={j:q.copy()for j,op,p,f,q,bits in replay(raw=1<<1354,end=26503)if j in keep}
X=Y[26472]
a,b,c,e,h,r,x8,x12,x20,x26,x35=[X[i] for i in (16,34,21,18,1,27,8,12,20,26,35)]
T=(e^h)&(c^e^r);W=Y[26458][15]
assert T==Y[25221][14] and Y[26389][23]==0
R0=(x8^x35)&(x20^x35)
V=e&h;A0=(x26^a)&(x12^a)
U=(e^c)&(h^e^r)
H=U&(h^e^b)&(a^b)
m1=H&(M^x35);m2=m1&(x20^h^x26);m3=m2&(x8^h)
assert R0==X[9]
F=V^A0;J=F^V^M^a^c^x20^R0
assert not (F^J)&m3
def fx(s):
 z=R0^((x8^h)&(a^h^s))^x26^a
 w=((x20^h^x26)&z)^M^h^a
 return z,w,(M^x35)&w
D=fx(F)[2];E=fx(J)[2]
assert D==Y[26503][30] and not (D^E)&H
L=V^((a^b)&(h^a^b^e^D))
assert W==M^h^e^(V&r)^(U&(h^V^((h^e^b)&(L^e^h^a))))
P=(c^r)&(h^r);Q=(a^c^h)&(b^T^c^h^E)
assert W==M^b^e^h^(h&b)^(r&e)^(T&(c^e))^(P&(b^c^e))^(Q&(a^E))^((P^b^h^r)&(Q^b^r)&(b^T))
labels,ix=np.unique(word(X,(16,34,21,18,1,27,8,12,20,26,35)),return_index=True)
print("labels",len(ix),"masks",[int(unpack(v)[ix].sum())for v in [H,m1,m2,m3]],"x",m3.bit_count())
print("on m3",labels[unpack(m3)[ix].astype(bool)].tolist())
print("miss", (F^J).bit_count(),(D^E).bit_count(),"first",pop0(F^J),pop0(D^E))
code1,ix1=np.unique(word([a,b,c,e,h,r,E],range(7)),return_index=True)
print("low",len(ix1),sorted(set(range(128))-set(map(int,code1))))
```

### strict_d1006fixnative.py

```python
from pathlib import Path
import sys
import numpy as np
import kickmix as km
from collections import Counter
def run(p,parent,shot=65536):
    sys.path.insert(0,sys.argv[3] if len(sys.argv)>3 else str(Path(parent).parent.parent/'verifiers'/'invsqrt'))
    import verify_submission_invsqrt as V
    spec=V.ProblemSpecInvSqrt.for_n_p(10,shots_per_x=64)
    rng=np.random.default_rng(1453)
    xs=rng.integers(1,spec.max_x+1,shot,dtype=np.uint64)
    xs[:4096]=np.arange(1,4097,dtype=np.uint64)
    def sha(p):return __import__('hashlib').sha256(Path(p).read_bytes()).hexdigest()
    def read(p):return str(km.Circuit.from_file(str(p))).splitlines()
    def log(s,**kw):print(s,kw)
    assert sha(parent)=='22b8439f7f9051f9098863e544591e3437f1f27f87ef5dac3960a84f4af0ee68' and sha(p)=='79f4304f2fa36b5862728885b33d0626cf79901f27de7a39bc870a8ad620ab0b'
    old=read(parent);new=read(p)
    k=len(new)-len(old)
    assert old[:25220]==new[:25220] and old[26608:]==new[26608+k:]
    assert not any('Z_POW' in v for v in old[25220:26608]+new[25220:26608+k])
    log('stage',parent=sha(parent),child=sha(p),hash_file=sha(__file__),delta=k,rotations_in_patch=0)
    assert sha(V.__file__)=="ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a"
    q=[]
    N=spec.max_x;M=(1<<N)-1
    xx=np.arange(1,N+1,dtype='u4')
    q=[int.from_bytes(np.packbits(((xx>>i)&1).astype('u1'),bitorder='little').tobytes(),'little')for i in range(22)]+[0]*14
    for l in old[:16531]:
        if 'if' in l:continue
        op,*args=l.split()
        if op not in ('X','CX','CCX','SWAP','CSWAP','HMR'):continue
        pins=[int(s[1:])for s in args]
        if op=='X':q[pins[0]]^=M
        if op=='CX':q[pins[1]]^=q[pins[0]]
        if op=='CCX':q[pins[2]]^=q[pins[0]]&q[pins[1]]
        if op=='SWAP':q[pins[0]],q[pins[1]]=q[pins[1]],q[pins[0]]
        if op=='CSWAP':
            i,j,k=pins;dd=(q[j]^q[k])&q[i];q[j]^=dd;q[k]^=dd
        if op=='HMR':q[pins[0]]=0
    def word(q,idx):
        z=np.zeros(N,dtype='u4')
        for i,j in enumerate(idx):z|=np.unpackbits(np.frombuffer(q[j].to_bytes((N+7)//8,'little'),'u1'),bitorder='little')[:N].astype('u4')<<i
        return z
    ys=word(q,[0,2,10,8,9,1,25]);uid=np.arange(1,spec.max_x+1)
    for k in range(11):
        ys[(4**k-1):(4**(k+1)-1)]+=128*k
    keys,ix=np.unique(ys,return_index=True)
    xs[4096:4096+len(ix)]=uid[ix]
    xs[-256:]=uid[-256:]
    log('panel',shot=shot,projected=len(ix),rng=1453,simulator=175,panelsha=__import__('hashlib').sha256(xs.tobytes()).hexdigest())
    assert __import__('hashlib').sha256(xs.tobytes()).hexdigest()=='f0fd11ccabbb937a690cfc78394e0d9dd97d945f778ac78146901fe6939de8e4'
    for j,file in enumerate((parent,p)):
        c=km.Circuit.from_file(str(file))
        xq,sq=V.validate_registers(c,spec)
        sim=km.Simulator(batch_size=shot,debug_print=False,counting_operations=True,seed=175)
        sim.clear_for_shot()
        sim.write_across_shots(xq,V.to_bits(xs,spec.width))
        sim.do(c)
        data=V.from_bits(sim.read_across_shots(xq))^xs
        scratch=sim.read_across_shots(sq)
        phase=np.array([V.half_turns_to_units(sim.read_shot_phase(i))for i in range(shot)],dtype=np.uint64)
        counts=sim.operation_statistics()
        print('run',__import__('hashlib').sha256(Path(file).read_bytes()).hexdigest(),'paid',counts.num_toffoli_like/shot,'T',counts.num_t_like/shot,'data errors',np.count_nonzero(data),'scratch',np.count_nonzero(scratch))
        log("native",sha=sha(file),paid=counts.num_toffoli_like/shot,T=counts.num_t_like/shot,rot=counts.num_z_pow(min_clifford_hierarchy_level=4)/shot,errors=[int(np.count_nonzero(data)),int(np.count_nonzero(scratch))])
        assert not data.any() and not scratch.any()
        if j==0:old=phase
        else:
            print('phase errors',np.count_nonzero(phase^old))
            bad=np.flatnonzero((phase!=old)|(data!=0)|scratch.any(axis=0))
            for i in bad[:20]: print(i,xs[i],hex(int(phase[i])^int(old[i])),np.flatnonzero(scratch[:,i]))
            assert not bad.size
            log("PASS",phase_errors=int(bad.size))
if __name__=='__main__':run(sys.argv[1],sys.argv[2])


```

### d1006_certify.py

```python
"""Launch the unmodified official verification with a checkpointable task map."""
import sys, os, json, hashlib, time, multiprocessing as mp, fcntl
from pathlib import Path
import kickmix as km
import numpy as np
cfile, vdir, key=sys.argv[1:4]
sys.path.insert(0,vdir)
import verify_submission_invsqrt as V
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
vs=sha(V.__file__)
assert vs=="ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a"
assert sha(cfile)==key
q=km.Circuit.from_file(cfile)
assert V._circuit_sha256(q)==key and q.num_qubits==36
spec=V.ProblemSpecInvSqrt.for_n_p(10,shots_per_x=64)
assert spec.num_shots==200540928
directory=Path("receipts_"+key[:12]);directory.mkdir(exist_ok=True)
with (directory/"owner.lock").open('a') as lock:
 fcntl.flock(lock.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
 print("START",os.getpid(),sys.version,np.__version__,sha(__file__),key,vs,time.asctime(time.gmtime()),flush=True)
 def checked_map(fn,tasks,max_workers):
  assert len(tasks)==583 and max_workers==4
  state=directory/(saltname+"64-chunks.jsonl")
  meta=[key,vs,saltname,spec.num_shots,5376,sha(__file__),np.__version__]
  completed=[]
  if state.exists():
   with state.open('r')as f:
    assert json.loads(next(f))==meta
    for ix,rec in enumerate(f):
     task,z=json.loads(rec)
     assert list(tasks[ix])==task
     completed.append((z[0],tuple(z[1]),*z[2:]))
  else:
   with state.open("x") as f:print(json.dumps(meta),file=f)
  print(saltname,"resume",len(completed),"/",len(tasks),flush=True)
  V._WORKER_FN=fn
  with state.open("a")as f,mp.get_context('fork').Pool(max_workers)as pool:
   for task,z in zip(tasks[len(completed):],pool.imap(V._call_worker,tasks[len(completed):])):
    completed.append(z)
    print(json.dumps([task,z]),file=f,flush=True)
    if len(completed)%16==0 or len(completed)==len(tasks):
     dt=time.monotonic()-t0
     print(saltname,len(completed),"/",len(tasks),"elapsed",round(dt,2),"ETA",round((len(tasks)-len(completed))*dt/len(completed),2),flush=True)
  V._WORKER_FN=None
  assert len(completed)==len(tasks)
  return completed
 V._run_parallel=checked_map
 for saltname in ('default','notebook'):
  valid=directory/(saltname+'64.json')
  if valid.exists():
   z=json.loads(valid.read_text())
   assert z['circuit_sha256']==key and z['verifier_sha256']==vs and z['status']=='PASS'and z['verified_shots']==spec.num_shots and z['salt']==saltname and z['batch_size']==5376
   print('already verified',saltname,sha(valid));continue
  t0=time.monotonic()
  print("run",saltname,"PID",os.getpid(),time.asctime(time.gmtime()),flush=True)
  z=V.verify(q,spec,salt=''if saltname=='default'else saltname,batch_size=5376,max_workers=4)
  assert z['circuit_sha256']==key and z['status']=='PASS' and z['verified_shots']==spec.num_shots
  z.update(verifier_sha256=vs,salt=saltname,batch_size=5376)
  with valid.open('x')as f:print(json.dumps(z,indent=2),file=f)
  print("official",z,flush=True)

```
