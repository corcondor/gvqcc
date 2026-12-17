# 逆平方根 D1163–1204｜補正を消したいときの「実到達立方体」と「逆向き閉包」

2026-12-17。**全回路の改善は0**。[D1092](https://github.com/corcondor/gvqcc/blob/ff73499ff8e26b0d255aa1be7dd73f811d78ea40/research/invsqrt-astra-notes/2026-12-17-47f84d39-d1092-delta-official-ja.md) 36Q・33回転・期待6T、1,390.0625 paid／58,586.518456のまま。1,390以下には純減1/16で足りる。新しい認定版・提出・公式再走はない。下記の二つは**別の分岐と別の候補モデル**であり、全回路の最適性や、任意の別算術での不可能性を主張しない。

## 1. 対象、前提の変更と資料

親SHA-256 `47f84d39b8940823488481c92550dd7069ed5b276f3457c2e8ec9bedfed05c83`。KickMix 1.0.0、KMXの宣言込み1始まり。L25221–26599のLF終端でのSHA-256 `eecc1cc149894fae4cdbaa3c4902a92e79bebc48c8731355895fe6e60d8ef585` は[先行D1016の同じ窓](https://github.com/corcondor/gvqcc/blob/ccace4ab78b1e55a0274b6a2649923e115654056/research/invsqrt-astra-notes/2026-12-17-67bf52b3-d1011-d1016-causal-guard-ja.md)と全命令一致を確認。親本体・外部親の固有変更は含めない。

- [D1006 §3](https://github.com/corcondor/gvqcc/blob/276ec647176008757211465fdd65061314b4234c/research/invsqrt-astra-notes/2026-12-17-79f4304f-d991-d1006-masked-product-three-paid-ja.md)：後段が読む点だけで積を合わせた。今回は、その**読取り関数自体が再合成前と後で変わる**ことを明示し、旧マスクを流用しない。
- [KickMix §II.1 (1)、§III.1.3](https://arxiv.org/html/2610.23832v2#S2.SS1) と [Kornerupほか §2.3](https://arxiv.org/html/2110.08973v3#S2.SS3)：測定によって0になった線の符号も結果ごとに比較。生の測定値を将来から先読みせず、Z・CZはその時刻に同時にある因子だけ。発火率と、量子入力上で値が1の割合は別。
- [Soeken §II (3)–(4)](https://arxiv.org/pdf/2005.01778) の二入力積＋アフィン配線を到達関数上で扱う。両制御を変えるときは (p+u)(q+v)+pq=qu+(p+u)v。uを固定すればvの係数を線形に解ける。複数段を変えたときに二次交差項を捨てない。
- [Arithmetic Tensor Geometry §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6108-L6145) の配置と終端の区別が着想。第3節はq14の役目をq26に直接渡す。一方、幾何学の評価量をpaidに換算してはいない。下記判定は本実験独自の限定モデル。Lean証明ではない。

## 2. b6101側：L26534を除くには、足りないのは次数1つ

b1354のみ生コイン1、他は0に固定。全履歴で通る必要があるので反例にはこの一履歴でよい。L26430直前の (q16,q34,q21,q18,q1,q27,q8,q12,q20,q26,q35)=(a,b,c,e,h,r,u,v,w,z,y)。加算はXOR。L26432・26443・26451・26458・26466・26483の主要な積を含むアフィン後の値は次のとおり。

```
T=(e+h)(c+e+r)      R=(u+y)(w+y)
J=(z+a)(v+a)+1+a+c+w+R       [q23]
Z=R+(u+h)(a+h+J)+z+a         [q9]
Y=(w+h+z)Z+1+h+a             [q15]
E=(1+y)Y                     [q30]
B=b+T, ℓ=a+c+h, Q=ℓ(B+c+h+E) [q7]
P=(c+r)(h+r)                 [q30 after L26475 HMR]
K=P+b+h+r
W=1+b+e+h+hb+re+T(c+e)+P(b+c+e)+Q(a+E)+K(Q+b+r)B
```

WはL26415で測る旧q15の符号。Eを置換するときQも一緒に変わるので、ブール差分 W(0)+W(1) は **ℓB(1+K)**。実入力3,133,452から得た11座標の1,554ラベルでは147点で1。先行の異なるW表現での95点とは92点違う。Yを替えるならさらに(1+y)を掛けて75点、Zは37点、Jは16点。これらは計算に使う条件であり回路の無料古典ガードではない。

L26518 HMR q7 b1381 のうち、L26534 CCZ q16 q15 q35に由来する ℓE の返済が狙い。b6101・b1354・b1381の従来同時発火は3/32。もし他の費用が同じでこれだけ消えれば1,389.96875だが、**以下では不採用**。まず下流のXOR+両制御変更を試し、Y候補2,048、Z候補20,480にはそれぞれ一致なし。これを繰り返す代わりに次のより強い必要条件を使う。

旧Qの形とWを観測する式は固定、J,Z,Yを任意の3つの二入力積・アフィンの結果に広げる。Eは任意のE′でもよいが、Qの測定直後にE′は残らない。無料位相線として11座標、T,R,P、さらに (c+e)(h+e+r), eh、上の3積とその任意のアフィン結合まで許す。ℓ=0かWの差分=1の計927点で、必要な ℓE′ の値は固定。3積の出力同士のCZまで含める緩和として、上記の基底（3積を除く）の5次以下の評価行列を用いると **rank 883→884**。

より小さい証人は下の64入力。全部で (a,c,u,v,w,z) が6次元の全立方体をなす。b=r=0、h=c、e=1+c、y=1+u、T=1、R=1+u+w、P=c、追加2値は1と0。従って ℓ=a、差分=a で、aE′=aE。aE が1になるのは **113,334,453,1334,1337,1809,1810** の7入力だけ。全立方体上でXORが1なので6次。これに対し、上の基底はこの面で全てアフィン。3積を新たに入れた後の任意の2線積は、合計4積で書けるので5次以下。具体的には線の積から後ろ向きに最後のゲート変数をその2因子へ置き換えるごとに、各単項式の因子数は高々1しか増えない（同一変数は二乗で元に戻る）。したがって無料補正は不成立。**別の非線形線、異時刻の新しい支払い、Q自体やWの読み方を変える場合は適用外**。

## 3. b6102側：q14を最終書込先へ先送りし、空く1線を使う案

別履歴：b325とb1354が1、ほか0。L26109直前を同順で (a,b,c,e,h,r,f,g,k,x,y)、q23=U、q14=R と再定義。第2節の記号は持ち越さない。

```
V=eh, m=a+b, H=b+h+e, F=(c+e)(h+e+r)
Z=(a+g)(R+h+b+y)             [L26119 q9]
Y=(h+y+x)(f+a+Z)             [L26128 q15]
I=U+V+m, E=I(Y+y+m)          [L26138 q30]
K=V+m(h+m+e+E)               [L26172 q7]
W=1+h+e+Vr+F(h+V+H(K+h+e+a))
```

従来はL26144でYを測り、L26160のF用にq15を使用、L26213のE測定後にL26230の条件付きCCZが必要。新案では、L26256–67のデータ書込みを先取りし、x′=x+Rをq26に直接置く。既知アフィン項は無償配線とし、Rを消してq14にFを置き、YをEの測定まで保持する。この案はL26260の旧q23払いまで考えなければ判定を誤る。

- X=(1,a,b,c,e,h,r,f,g,k,x′,y)。Rを生存値に数えない。L26119,26128は新しいZ′=p q、Y′=t(Z′+s)+j に作り替える。p,q,t,s,j はX,U,Vのアフィン。先頭積のアフィン差はsやjに吸収した。必要なYの値だけを固定すると Wから HmFI=1 の41点が残る。そこでX,U,Vは定数込み9方向。Yは2次以下に入らない。先頭積の非定数2平面10,795→3次の必要条件に合う196平面→t付き3,584組→実式32組。固定tでY′のs,jを同時に解いた核2方向は、t²=tを使う恒等的な違いのみ。
- HmF=1の95点に拡張。X,U,Vの階数は10、41点で消える追加方向はU+Vの1本。よって5因子の持ち上げは各2通り、32×32=1,024ケース。q26だけを後で直す構成ではなく、出口Xは固定する。
- 最後の有料演算後、後払いを観測可能なZ・CZと可逆アフィン操作だけで全て終える場合の必要条件を作る。データ側A₀=span(X,F,V)とし、F,Vをいつでも使用できると**緩和**。未清算方向 H₀=span(U+V,Z′,Y′,E′,K′)。Aₙ₊₁=Aₙ+(H₀∩Q₂(Aₙ)) を不動点まで繰り返す。Q₂は定数・線形を含む二次の評価空間。最後に測る方向ほど、後に残る線の2次の組合せでなければ新規コイン係数を無料で消せない。そこで物理消去順と逆向きに足す。独立の新規コイン、固定したデータ経路、正確な符号、返済時に外部の新規非線形値を足さない前提。新コインの値でデータ経路を変える再合成にはこのまま適用しない。
- 結果：閉包に不足4方向が768件、3方向192件、2方向64件。**全方向を返せるもの0**。この検査は「少なくとも2 paidかかる」という意味ではない。後段で別の既払い積を使える場合、その実出現時刻・履歴まで合わせた別の辞書が必要。次はその新しい経路だけを比較する。同じ保持先の再列挙はしない。

## 4. 反例用コード

2026-12-17 JST。Linux / Python 3.12.16 / KickMix 1.0.0。下のコードを末尾LFつき `d1204_witness.py` として保存（SHA-256 `7a1299df9fcf9d2c87fb1b0be45b63729f83051f03c8bc517b1b6a6b802b7823`）。`OPENBLAS_NUM_THREADS=1 nice -n17 python -Bu d1204_witness.py strict_d1092.kmb`。単体の再生は実時間2.935秒、user 2.917秒、sys 0.017秒。ここでの入力部分集合は反例を再生するためだけで、採用の全入力・全履歴試験の代わりではない。結果は上記64、7入力、10795、196、3584、32、欠損分布。全体の公式検証は走らせない。

```python
import hashlib, sys
from itertools import product
from pathlib import Path
import kickmix
p = Path(sys.argv[1])
assert hashlib.sha256(p.read_bytes()).hexdigest() == '47f84d39b8940823488481c92550dd7069ed5b276f3457c2e8ec9bedfed05c83'
d = [''] + str(kickmix.Circuit.from_file(p)).splitlines()
assert hashlib.sha256(('\n'.join(d[25221:26600])+'\n').encode()).hexdigest() == 'eecc1cc149894fae4cdbaa3c4902a92e79bebc48c8731355895fe6e60d8ef585'
xs = [7,82,83,113,114,325,327,329,330,334,337,338,339,341,442,445,
      446,447,450,451,453,457,458,461,462,1298,1299,1302,1309,1311,
      1317,1318,1326,1329,1330,1334,1337,1338,1345,1346,1347,1354,
      1355,1363,1366,1367,1765,1766,1770,1778,1782,1786,1789,1801,
      1805,1809,1810,1821,1825,1826,1830,1833,1842,1846]
def run(x,alt=False):
    q = [(x >> i) & 1 for i in range(36)]
    b, st, f = [0]*6112, [], 1
    witness = {}
    for k, line in enumerate(d[1:26535],1):
        op,*args=line.split()
        if op in ('APPEND_TO_REGISTER','REGISTER'):continue
        g=f
        if 'if' in args:
            g&=b[int(args[-1][1:])]; args=args[:-2]
        if op=='PUSH_CONDITION': st.append(f);f=g;continue
        if op=='POP_CONDITION': f=st.pop();continue
        if not g:continue
        t=[int(w[1:]) for w in args if w[0] in 'qb']
        if k in (26109,26415,26430,26460,26473,26486,26518):witness[k]=q.copy()
        if op=='HMR':q[t[0]]=0;b[t[1]]=int(t[1]==1354 or alt and t[1]==325)
        elif op=='BIT_INVERT':b[t[0]]^=1
        elif op=='X':q[t[0]]^=1
        elif op=='CX':q[t[1]]^=q[t[0]]
        elif op=='CCX':q[t[2]]^=q[t[0]]&q[t[1]]
        elif op=='SWAP':i,j=t;q[i],q[j]=q[j],q[i]
        elif op=='CSWAP':
            z,i,j=t
            if q[z]:q[i],q[j]=q[j],q[i]
        else:assert op in ('Z','CZ','CCZ','Z_POW','NEG')
    return witness
cube=set()
odd=[]
for x in xs:
    s=run(x)
    a,b,c,e,h,r,u,v,w,z,y=[s[26430][j] for j in [16,34,21,18,1,27,8,12,20,26,35]]
    T,R=s[26430][14],s[26430][9]
    E,Q,P=s[26460][30],s[26473][7],s[26486][30]
    B=b^T; ell=a^c^h; K=P^b^h^r
    cube.add((a,c,u,v,w,z))
    assert (b,r,h,e,y,T,R,P)==(0,0,c,1^c,1^u,1,1^u^w,c)
    def phase(E):
        Q=ell&(B^c^h^E)
        return 1^b^e^h^(h&b)^(r&e)^(T&(c^e))^(P&(b^c^e))^(Q&(a^E))^(K&(Q^b^r)&B)
    assert phase(E)==s[26415][15] and Q==s[26518][7]==ell&(B^c^h^E)
    assert phase(0)^phase(1)==ell&B&(1^K)==a
    if a&E:odd.append(x)
assert cube==set(product((0,1),repeat=6))
assert odd==[113,334,453,1334,1337,1809,1810]
print(len(cube),odd)

def other(x):return run(x,True)

from collections import Counter
from functools import reduce
from operator import xor
ys=[21,41,59,85,113,114,115,163,165,233,234,235,334,335,337,338,339,341,342,453,454,455,457,458,459,461,462,651,653,654,655,657,658,659,661,662,663,931,933,934,935,937,938,939,941,942,943,945,1333,1334,1337,1338,1341,1342,1345,1346,1347,1350,1351,1354,1355,1358,1359,1362,1363,1366,1367,1809,1810,1814,1817,1821,1825,1826,1830,1833,1837,1841,1842,1846,2601,2602,2609,2617,2625,2630,2637,2645,3721,3737,3751,3753,3782,5329,7225]
YQ=[other(x)[26109] for x in ys]
def gen(k):return sum(q[k]<<j for j,q in enumerate(YQ))
M=(1<<len(ys))-1
a,b,c,e,h,r,f,g,k,x,y,U,R=map(gen,[16,34,21,18,1,27,8,12,20,26,35,23,14])
V=e&h; m=a^b;H=b^h^e
F=(c^e)&(h^e^r)
Z=(a^g)&(R^h^b^y)
Y=(h^y^x)&(f^a^Z)
I=U^V^m
assert F==m==H==M and I.bit_count()==41
X=[M,a,b,c,e,h,r,f,g,k,x^R,y]
base=[M,a,c,f,g,k,x^R,y,U]
def gauss(L):
    piv={};ker=[]
    for i,z in enumerate(L):
        t=1<<i
        while z:
            p=z.bit_length()
            if p not in piv:piv[p]=(z,t);break
            zz,tt=piv[p];z^=zz;t^=tt
        if z==0:ker.append(t)
    return piv,ker
def expr(t,L):return reduce(xor,(w for i,w in enumerate(L)if t>>i&1),0)
def solve(P,x):
    c=0
    while x:
        if x.bit_length() not in P:return None
        y,m=P[x.bit_length()];x^=y;c^=m
    return c
def q2(L):return [x&v for i,x in enumerate(L)for v in L[:i+1]]
def rank(L):return len(gauss(L)[0])
def basis(L):return [v for v,t in gauss(L)[0].values()]
def closure(H0):
    A=basis(X+[V,F])
    total=rank(A+H0)
    while len(A)<total:
        Z=q2(A)
        _,ker=gauss(Z+H0)
        n=len(A)
        A=basis(A+[expr(i>>len(Z),H0) for i in ker])
        if n==len(A):break
    return total-len(A)
assert rank(base)==9 and rank([x&I for x in base])==9
assert rank(X+[U,V])==10 and rank([x&I for x in X+[U,V]])==9
assert rank([x&I for x in q2(base)]+[Y&I])==rank([x&I for x in q2(base)])+1
X1=[x&I for x in base]
B=gauss(q2(X1))[0]
C=[expr(i,X1)for i in range(512)]
st=Counter();r0=r1=r2=r3=0
for i in range(2,512,2):
    for j in range(i+2,512,2):
        if not i<j<(i^j):continue
        z=C[i]&C[j];r0+=1
        if solve(gauss([w&z for w in X1]+basis(q2(X1)))[0],Y&I)==None: continue
        r1+=1
        for l in range(2,512):
            v=(C[l]&z)^(Y&I)
            if solve(B,v)==None:continue
            r2+=1
            P,K=gauss(X1+[w&C[l]for w in X1])
            sol=solve(P,v)
            if sol is None:continue
            assert len(K)==2
            r3+=1
            for code in range(32):
                u1,u2,u3,u4,u5=[expr(t,base)^((V^U)if code>>pc&1 else 0)
                                      for pc,t in enumerate([i,j,l,sol>>9,sol&511])]
                z1=u1&u2
                y1=(u3&(z1^u4))^u5
                assert (Y^y1)&I==0
                e1=I&(y1^y^m)
                k1=V^(m&(h^m^e^e1))
                st[closure([U^V,z1,y1,e1,k1])]+=1
print(r0,r1,r2,r3,st)
assert (r0,r1,r2,r3)==(10795,196,3584,32) and st==Counter({4:768,3:192,2:64})
```
