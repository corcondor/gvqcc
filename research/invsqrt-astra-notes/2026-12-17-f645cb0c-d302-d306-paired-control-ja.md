# 逆平方根36Q D302–306：片側の積を無効化する対入力と、回収不能な位相

**結論。** [D193](https://github.com/corcondor/gvqcc/commit/e1cb722adf64fd12b44690e302e95e7ecd2093d1) の L24586 からの12入力・6積モデルでは、L24752/54 が q7, q15 の XOR しか必要としないことを使っても、前の欠落符号 b1384·B は無償では戻らない。実際に到達する670組の入力だけから示す。**全回路の不能や最適性ではない。** 親は `f645cb0c6e62aa292a882d8f3cb516e2b0807096f705940e324e795c88835000`、登録23行込み・1始まり、36Q、33一般角、1,391.71875 paid、期待費用58,646.143456。採用差0、新たな公式実行なし。

## 1. 何を変えるか

今回の問いは「2本を個別には復元せず、算術が読む XOR だけ返す。余った方向に前段の測定位相を載せられるか」。既出の b2010 や q8/q9 の消去をもう一度解くのではない。

- [D193の成功](https://github.com/corcondor/gvqcc/commit/e1cb722adf64fd12b44690e302e95e7ecd2093d1) は q25 と q31 の共通差を既払積経由で返した。今回は q7 と q15 の共通差を自由にし、以前は固定していた **次段の6積自体** を変更する。[D239–241](https://github.com/corcondor/gvqcc/commit/51eeda1b9623af3f923a19915617152dc721e533) は異なる q24 の単独復元と共同出力を切り分けた。今回は両線の個別値を捨てても残る制約を判定する。[関連実装・原票の比較](https://github.com/corcondor/gvqcc/commit/1543a0ad205d5512b8b6a4b6dccdba3b54239758)。
- [KickMix §II.1 (1)](https://arxiv.org/html/2610.23832v2#S2.SS1)、[Kornerup–Sadun–Soloveichik §2.3](https://arxiv.org/html/2110.08973v3#S2.SS3)：HMR の結果 m を固定しても、捨てた f の符号 mf が残る。古典履歴の合法な置換は [#652 の dual_coin_transport](https://github.com/corcondor/gvqcc/blob/fe718208437bf78b64b3d25756a9064e21b6c610/research/invsqrt_joint_measurement_syndrome/JointSyndrome.lean) と同様に因果の検査を別に要する。ここでは履歴の対応を変えない。
- [Soeken 式(4)](https://arxiv.org/abs/2005.01778) の XOR–AND グラフで、積の因子はそれ以前の列のアフィン結合。時刻を跨いで既に消えた列も読めると緩める。[Arithmetic tensor geometry §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf) は値を置く座標を変える発想。以下の次数・積下界は有限集合で別に証明したもので、幾何学的価格の paid 換算ではない。

## 2. 旧案の穴と時間断面

L24421..24577 の旧案 D245 は L24577 HMR q23 b1407 とその補正を先に動かし、L24421 HMR q7 b1783 を遅らせる。中間の旧 q7 の用途を q23 に回し、L24541 CCZ q9 q6 q5 を b1782 内の X q5 / CZ q7 q5 / X q5 で置く。前後のデータ・古典ビットは一致し区間 5→4.5 だが、L24561 HMR q9 b1384 後の L24564 CZ q11 q23 が払えない。L24398 直前の A=q23, B=q9, ℓ=q11 に対し B=ℓA。符号差は mB (m=b1384)、B=1 は272,172入力。旧案の差を再探索せず、**この符号を後で回収**する。

D302b では z₀=A, z₁=B, zᵢ=zᵢ₋₁(1⊕qⱼ)、(i,j)=(2,6),(3,5),(4,10),(5,33),(6,12)。積は L24401,24405,24430,24434,24469 の直前で読む。全3,133,452入力の形式データで親の (A,ℓ,後続5因子) は128/128通り。U=A⊕z₂,V=B なら A=U∨V, z₂=V(1⊕U) だが、5線で z₅,z₆ の直前に直近の制御を残しつつ各1方向を捨てる 15×15 形の終端では、A の遅延符号と三次符号1個まで許しても向きを逆にした消去閉包で通過0。この固定した線形配置のみの試験。

次に L24671,24675,24718 の3積で回収を試した D303。L24671 の q2,7,8,11,15,19,20,24 から202語。b1407 の実補正は c=q14@24672、a=q30@24685、b=q30@24725、p=q2@24671 により

```
D = a XOR b
A = c XOR a·(1 XOR p XOR q8@24671 XOR c) XOR b·(p XOR a)
```

c,D,A,B の最小次数は2,2,4,5。c を先に作り残りの中間積を変える枝で、三次の候補95,445類のどれも B を二次空間に落とせなかった。ここから入口をさらに前へ広げた。

## 3. 6積を変えて、2線の個別値を外す

L24586 直前の X=(q9,4,8,20,0,3,33,12,19,24,11,2)。q9 は L24578 で q30 と交換済み。ℓ はこの q11。PC はすべて実行直前。L24589,24600,24632,24671,24675,24718 の6個の CCX を任意の6積に替えてよいとする。L24672 の (g,e,n,c)=(q7,23,15,14)。q19 は L24752 と L24754 で R=g⊕n のみを算術読取り、q4 は L24831 に e、L24956 で q14 は q24 と交換。q2 の更新 D=a⊕b。g,n 個別にかかる対角・測定などの追加制約は緩和し、e,c,R,D のデータと、**残差 B だけ**を要求する。Z/CZ とアフィン再配線・測定の符号は、時刻を無視した全中間列の二次以下の和まで許す。追加 T や別の測定基底、他の量子線を因子として持ち込む設計は含まない。

以後 Qⱼ(W) は列空間 W の次数 j 以下の積が張る評価空間。固定履歴で m=1、他の HMR 出力は0とする。m の親での唯一の読取りは L24562。したがってこの履歴のデータは全零履歴と同じで、どちらの入口も X は1,357語。全履歴の等価を主張するならこの1履歴でも必要。

- D304：K=span(1,X), C=K+span(e,c), M=C+span(R,D) は次元 13,15,17。g,n を個別に要求すると18次元。6積なら個別要求では追加方向が最大1本で B が三次外。R だけなら追加2方向まであり、B∈Q₄(M) だが B∉Q₃(M)。最初の追加方向 H=pq (p,q∈C) に対する必要条件 B∈Q₃(M)+H·Q₂(M) を調べると、法線3,088、積平面1,073,152、残り1,064,992。この件数は合成成功数ではない。
- D305 の最初の案は H=ℓ(q8⊕q24)。ℓを固定すると積を1個減らせるが、R,D を3積では作れない。D306 はこの反例を全候補の共通条件に変えた。

## 4. D306：同じ670組での証明

各 X から ℓ のみを除いた射影に対し、ℓ=0/1 が**両方とも実入力として存在**する670組を取り出す。最初の実入力対は (1917,135),(11,1302),(4362,5849),(6243,5189)。実際の外側の量子線まで一致する必要はない。外側を因子に使わないというモデルだからである。対応する g,e,n,c,D,A の評価はそれぞれ同じで、B のみ 0 と A に分かれる。

S=span(1,Xからℓを除いた11本,e,c)。670行で次元14。Q₂, Q₃, Q₄, Q₅ の次元は 83,268,507,643。R は2次、D は最小4次、A は最小5次。D の3次外は16点、A の4次外は72点の双対証人を下のコードで再検査できる。

**データ補題。** 同じ670行・同じ S から R,D はちょうど4積を要する。上界は下の具体的な4組のマスク。3積だと D は最後の積を必要とする。j 個の二入力積で次数は高々 j+1（最後の積を1変数とし、ブール多項式を多重線形化して順に代入すると1積ごとに高々1増える）。最後の積は4次を持つので2次の R はその前でできる。R は1積では不可能。よって初積 H=pq の後、2積目で R、3積目で D を作る必要がある。

Z=S+span(R) とすれば D∈Q₂(Z)+H·Z。従って h=p,q,p⊕q のそれぞれで hD∈Q₃(Z)、かつ h=0/1 の各側で D は Z の二次以下。これは各側で pq がアフィンになるからである。定数差を同一視した法線73→平面326→上記 D の必要条件52→R を1積で置ける20→その次に D を1積で置ける0。1積判定は f=hu⊕v が存在することと、h の各側で f がアフィン、の同値を使う。定数・従属因子は有用な初積にならない。

**対入力補題。** e,c は必要出力で K に対して独立な2方向。使用時刻を緩和し初めから e,c を無料で与えれば、6積全部を合わせた空間のうち C を超える新方向は高々4。C とそれ以前の方向に従属する積はアフィン式で置換できる。したがって S と ℓ から高々4積で済まなければならない。

1. 最初に ℓ を含む因子を持つ積を取る。その直前までの**非線形積値はすべて ℓ 非依存**で、因子は ℓ⊕u(x) と書ける。u は S と先行積のアフィン式。670組の各行で ℓ←u(x) としても実在する対のどちらかに必ず留まる。物理的に測定して分岐するのではなく、必要条件を調べるための代入である。この積は丸ごと0になる。以後 ℓ を u に代えても新たな積は不要で、両側で不変な R,D が同じ670行で3積以下となり、データ補題に反する。
2. どの積にも ℓ を使わないなら全データ列は ℓ の定数倍と ℓ 非依存部の和である。無料の二次符号 F の差 F(0)⊕F(1) は S と計算した高々4積の**線形包**に属する。必要な差は B(0)⊕B(1)=A。A は5次なので第4積 H₄ が5次であり、A=H₄⊕a₀, deg(a₀)≤4 が必要。一方 R,D の次数は2,4だから R=r₀⊕αH₄, D=d₀⊕βH₄ で α=β=0。いずれも最初の3積だけでできてしまい、再び矛盾する。

これで D304 を通った106万超を個別に合成せずに除外できる。同じ中間積を増やすのでなく、ℓ が実データの因子となる次段 L25598・25609 の出力を変更可能にするのが次の別仮定。

## 5. 独立に再生する最小コード

D193 を所有する環境で以下を `paired306.py` として保存し、`nice -n 17 env OPENBLAS_NUM_THREADS=1 python -Bu paired306.py D193.kmb`。Python 3.12.16、KickMix 1.0.0、NumPy 2.3.5。入力ファイルは同梱しない。固定履歴の**下界証明**であって公式採点器ではない。コードはランダム性なし。実際に別実装で実行し、670組のバイト列 SHA-256 `aa5bbc16897a6d166f9b90fd86af4af52053d1a878cf547c4386ff83baaca100`、次数表、[73,326,52,20,0] の一致を確認した。

```python
import sys, hashlib, struct, itertools
from functools import reduce
from operator import and_, xor
import kickmix as km

f=sys.argv[1]
assert hashlib.sha256(open(f,'rb').read()).hexdigest()=='f645cb0c6e62aa292a882d8f3cb516e2b0807096f705940e324e795c88835000'
L=['']+str(km.Circuit.from_file(f)).splitlines()
assert L[24561]=='HMR q9 b1384' and L[24586]=='CX q9 q8'
def columns():
    # bit i encodes x=i+1. Build input planes including x=0 then drop it.
    n=3133452
    all1=(1<<(n+1))-1
    q=[0]*36
    for k in range(22):
        b=1<<k
        pattern=(b'\0'*(b//8)+b'\xff'*(b//8) if k>=3 else bytes([0xaa,0xcc,0xf0][k:k+1]))
        q[k]=int.from_bytes((pattern*(1+n//(8*len(pattern))))[:n//8+1],'little')&all1
    bits=[0]*6112; stack=[]; live=1
    for i,s in enumerate(L[:24726]):
        if i==24398:A=q[23];B=q[9];assert B==q[11]&A
        if i==24586:X=[q[k]for k in (9,4,8,20,0,3,33,12,19,24,11,2)]
        if i==24672:g,e,n0,c=[q[k]for k in (7,23,15,14)]
        if i==24685:a=q[30]
        if i==24725:return [z>>1 for z in X+[g,e,n0,c,a^q[30],A,B]]
        if i<=23:continue
        op,*v=s.split();ok=live
        if 'if'in v:ok &= bits[int(v[-1][1:])];v=v[:-2]
        if op=='PUSH_CONDITION':stack.append(live);live=ok;continue
        if op=='POP_CONDITION':live=stack.pop();continue
        if not ok:continue
        p=[int(y[1:])for y in v if y[:1]in ('q','b')]
        if op=='X':q[p[0]]^=all1
        elif op=='CX':q[p[1]]^=q[p[0]]
        elif op=='CCX':q[p[2]]^=q[p[0]]&q[p[1]]
        elif op=='SWAP':u,w=p;q[u],q[w]=q[w],q[u]
        elif op=='CSWAP':
            t,u,w=p;d=q[t]&(q[u]^q[w]);q[u]^=d;q[w]^=d
        elif op=='HMR':q[p[0]]=0;bits[p[1]]=int(p[1]==1384)
        elif op=='BIT_INVERT':bits[p[0]]^=1
        else:assert op in ('Z','CZ','CCZ','Z_POW','NEG')
def paired():
    import numpy as np
    v=np.zeros(3133452,'u4')
    for i,z in enumerate(columns()):
        v|=np.unpackbits(np.frombuffer(z.to_bytes((len(v)+7)//8,'little'),dtype='u1'),bitorder='little')[:len(v)].astype('u4')<<i
    a,ix=np.unique(v,return_index=True);tab={int(w&4095):(int(w>>12),int(x)+1)for w,x in zip(a,ix)}
    assert len(a)==len(tab)==1357
    pairs=[];proj=[]
    for x in sorted(tab):
        if x&1024 or (x|1024)not in tab:continue
        u,j=tab[x];v,k=tab[x|1024]
        assert u<64 and (v^u)==((u&32)<<1)
        pairs.append((1+2*x,j,k));proj.append(x+(u<<12))
    assert len(pairs)==670
    print(pairs[:4],hashlib.sha256(b''.join(struct.pack('<III',*r)for r in pairs)).hexdigest())
    a=[sum(((x>>k)&1)<<i for i,x in enumerate(proj))for k in range(18)]
    g,e,n,c,D,A=a[12:]
    S=[(1<<670)-1]+a[:10]+[a[11],e,c]
    return S,g,n,D,A
def base(V):
    d={};z=[];ker=[]
    for i,t in enumerate(V):
        x=t;j=1<<i
        while x:
            k=x.bit_length()
            if k not in d:d[k]=(x,j);z.append(t);break
            w,y=d[k];x^=w;j^=y
        if not x:ker.append(j)
    return d,z,ker
def has(V,x):
    d=V if isinstance(V,dict) else base(V)[0]
    while x and x.bit_length()in d:x^=d[x.bit_length()][0]
    return x==0
def powers(V,k):
    return base(V+[reduce(and_,c)for i in range(2,k+1)for c in itertools.combinations(V[1:],i)])[1]
def comb(V,m):return reduce(xor,(x for i,x in enumerate(V)if (m>>i)&1),0)
def normals(V,x,T):
    N=[h>>len(T)for h in base(T+[v&x for v in V])[2]]
    assert N[0]==1
    return {comb(N,i)for i in range(2,1<<len(N),2)}
def sides(V,x,h,O):
    return all(has([u&k for u in V],x&k)for k in (h,h^O))
def one(V,x):
    if has(V,x):return True
    return any(sides(V,x,comb(V,h),V[0])for h in normals(V,x,powers(V,2)))
S,g,n,D,A=paired();O=S[0];R=g^n
for i in range(2,6):
    V=powers(S,i);print(i,len(V),[int(has(V,z))for z in (R,D,A)])
for k,m,z in [(3,0x6c0006c000000000000000000000000000000000000d80006c000000,D),(4,0xa0000002a20a8a929000a00000029105454948002800003602a404525292002800003602a4045252920,A)]:
    assert (z&m).bit_count()%2==1 and all((p&m).bit_count()%2==0 for p in powers(S,k))
Y=S[:]
for u,v,w in [(7,26,24),(287,4126,4096),(16897,33280,40969),(1033,49673,9)]:
    Y.append((comb(Y,u)&comb(Y,v))^comb(Y,w))
assert Y[14:16]==[g,n] and Y[16]^Y[17]==D and not one(S,R)
Z=S+[R];Q=powers(Z,2)
N={j for j in normals(S,D,powers(Z,3))if sides(Q,D,comb(S,j),O)}
tot=[len(N),0,0,0,0]
for p in N:
    for q in N:
        if not p<q<(p^q) or (p^q)not in N:continue
        tot[1]+=1;H=comb(S,p)&comb(S,q)
        if not has(Q+[H&f for f in Z],D):continue
        tot[2]+=1
        if has(Z,H) or not one(S+[H],R):continue
        tot[3]+=1
        if one(Z+[H],D):tot[4]+=1
print(tot);assert tot==[73,326,52,20,0]
```

実験原票の追跡用：D306 元実装 SHA-256 `05e22c96f210209f149fa1c018f6edb8469a5a60c2f0d45c3604cc2e79962125`、証人台帳 `5460334a103670a4af84a534d79681c5859cc6bc860604d53e611c19a82a8ec7`。壁1.013秒・CPU1.012秒（射影0.702秒、次数と枝刈り0.150秒を含む）。D304 の前処理込み壁330.067秒は別の弱い必要条件で平面を列挙・保存する時間であり、同一処理の速度比とは扱わない。D302の初回は定数未定義で停止し、D302b 修正後の結果だけ採用。ここでの有限計算と証明は Lean 型検査済みという意味ではない。