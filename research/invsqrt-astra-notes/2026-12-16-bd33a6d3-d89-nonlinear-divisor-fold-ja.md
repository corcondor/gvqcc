# D89　分母巻戻しを「超平面の両側で別々の方向に折る」と安くなるか

**結論：折り方は新たに28組通る。ただし指定した実装では10積以上。現行の期待9.5 paidより悪く、置換しない。** 新しい定理や公式更新ではない。基準 [D19i](./2026-12-16-bd33a6d3-d16-d19-official-both-salts-ja.md) SHA-256 `bd33a6d3e79f34871095017bd8af452a60fbd4ed3ed39869e708a8c3fa7ca5bb`、36Q、33一般角、期待実行1,391.9375 paid、費用58,654.018456。全体差0。KMB生成、公式再検証、提出なし。

## 固定した入口、変えた前提

[既出D58–59](https://github.com/corcondor/gvqcc/blob/def8afd64c82b035cf19d932dc2847bddd4d2904/research/invsqrt-astra-notes/2026-12-16-bd33a6d3-d58-d59-terminal-product-ja.md) は差分方向を全域で1本に固定し、255本中129しか通らなかった。今回は**方向を、量子データの1つの線形形式の値に応じて可逆に切替える**。測定して古典条件にするのではない。

KickMix KMX宣言込み1始まり。L18046 `HMR q9 b2710` の値 G を、L21217 `Z q9 if b2710` とL21294以後の次行のために再生する。L20861 直前に下位から A=(q35,q16,q34,q21,q18,q1,q27), S=q7, Z=q23, X=(q11,q6,q5,q10,q33,q12,q20,q8,q26) とする。測定結果を0固定した全合法3,133,452入力で

- B=128+A, U=(X xor 128)+511(1−Z), K=floor((66047+2B−U)/(4B))。S=K mod 2、G=floor(−K/2) mod 2。
- W=(X xor 128)+(1−2S)(2B+1)。L21034 直前では A′=A xor S（最下位だけ）、X′=(W mod 512) xor 256、Z′=Z xor [W<0] xor [W≥512]。反転あり2,472,698、なし660,754。
- x=A+128S に関して G は191状態上一価。昇順 x+256G を uint16 little-endian とした SHA-256 は `902dfec465e7779ea4e749289aca1154196c7fbd2d85c16396b3152aac34ecf7`。同じ状態表は旧D30のビット順を戻したものと一致。

親は L21041/21058/21080/21097/21113/21129/21167/21185 `CCX q35 q16`（アフィン再配線込み。標的 q9,q14,q15,以後q30）、L21215 `CCX q7 q35 q9`、L21224 `CCZ q16 q1 q35` if b2713。今回の上限は逆算・HMR位相・作業線を無料とした9.5 paidの置換。親の S と G が後段で必要な条件は固定する。

## 1. 2方向を1積で折る

以下 GF(2)、hx はマスクhとの内積。0でない異なる u,v を hu=hv=0、mu=mv=1 として

$$
z=x+(mx)u+[(hx)(mx)](u+v),\quad G(x)=H(z)+(mx)\ell(z)
$$

と置く。ℓ はアフィン。mz=0 かつ hz=hx。mx と z を持てば逆変換できる。h=0側のu対、h=1側のv対で G の差が z のアフィン関数に一致する必要があり、両方到達しない対では残りから H を定義できるため、**この形での関数分離には十分**。幅や返却には十分でない。

片側の検査は 64,770 → 275（各対の両端に同じ差を課す）。順序付き (h,u,v) は4,080,510→19。そこからmを入れた1,216個のうち共通ℓがあるのは28。最初の棄却 (16,129,130,7)、通過 (16,129,130,3)。この例で j=(z AND 127) xor (z>>7) とおくと ℓ=jの下位1ビット、Hの真理値（bit j）は次の通り。未到達は拘束なし。

```text
到達マスク C = ffffffffe7fbffffbbbbffffffffffff
H & C        = 7d825ca7c27825a78383c3a53853beee
```

独立再生の核（標準Python、rawは上記191状態の辞書。D30を変換して別実行し、28組を並び順まで照合済み）：

```python
def dot(a,b): return (a & b).bit_count() & 1
def affine(P):
    B={}
    for x,b in P:
        x |= 256
        while x and x.bit_length() in B:
            y,c=B[x.bit_length()]; x ^= y; b ^= c
        if x: B[x.bit_length()]=(x,b)
        elif b: return False
    return True
out=[]
for h in range(1,256):
    Q=[a for a in range(1,256) if dot(a,h)==0]
    def pairs(a,t):
        return [(x,raw[x]^raw[x^a]) for x in raw
                if dot(x,h)==t and x^a in raw]
    U,V=({a:pairs(a,t) for a in Q if affine(pairs(a,t))} for t in (0,1))
    for u in U:
        for v in V:
            if u==v: continue
            for m in range(1,256):
                if not dot(m,u)*dot(m,v): continue
                if affine([(x,b) for x,b in U[u]+V[v] if not dot(m,x)]):
                    out.append((h,u,v,m))
assert len(out)==28
```

## 2. 旧8積を新座標に移した積空間の限界

28件全てで u,v の一方は129。必要なら両側を交換し、jを上の形に統一する。実到達は116〜125セルで、差分から決まるℓは各1通り。旧8つの制御積 P は旧 A′ の全128値上で評価し、それを**新しい j** の値として読み直す。I=span(1,j,ℓ·j₀,…,ℓ·j₆) は次元14。末尾の積へ移せるかを問わず、ここでは緩和として I の全てを開始時から費用0で使えるようにした。

W=I+span(P,H) から出ないXOR–ANDだけを検査。各非零な第1因子 a（定数を除く）ごとに W 外成分が消える b を積 ab の線形核で列挙。a,b,a+b の順を正規化し、I を法に両因子が既生成なら積を足す操作を閉包まで反復する。

- 24件は dim(W/I)=9、H座標256、閉包は8次元で生成不可。
- 4件は dim(W/I)=8、H座標178。7積なら全中間値と H がともに入る真の超平面が存在する。Hを含む127本それぞれに生成を制限すると全滅。

よって **折り込み1積、jだけを入力とするH実装8積以上、終端乗算1積を別々に行うモデル** で最低10。折り込みとHの共同合成、旧基底を外した新積、SやGそのものが不要な次行との共同化にはこの下界を適用しない。28×127の方向で H の到達対上の差分が3次以下になる例は0。

## 3. 旧基底を外しても使える必要条件と限界

[Braulov ほか、arXiv:2612.22834v1 §3、補題3.3の証明と3.4](https://arxiv.org/html/2612.22834v1#S3) の回路分割・2点を保つアフィン制限だけを使った。穴のある真理値表を論文の全面的な分散条件と同一視しない。[Soeken §II (2),(4)](https://arxiv.org/pdf/2005.01778#page=2) のXAGでHをk積と仮定し、最後の3積に送る6ビット T と最終出力の加算項 c を最初の k−3 積で作る。もし T(y)=T(y+v) なら、両点を含み (T,c) がアフィンな (10−k) 次元の平坦部分空間があり、その中で両端とも到達する全ての対で H の差が一定になる。

v を法とする6次元空間で、3平坦（11,160個）または4平坦（2,604個）を列挙。方向別の差0と差1の真理値をD₀,D₁、平坦の64ビットマスクをFとし、F∩D₀ か F∩D₁ のどちらかが空の F の和集合をとる。そこに入らない対だけが不適合。

| Hの仮説 | 元の平坦次元 | 28件合算の到達点対 | 同一ラベル不可 | 未棄却 |
|---|---:|---:|---:|---:|
| 6積 | 4 | 202,172 | 2,153 | 200,019 |
| 5積 | 5 | 202,172 | 179,671 | 22,501 |

最初の H でそれぞれ y=2,v=3 と y=0,v=1 が反例。「同じラベルでない」が証明できるだけで、その対をそもそも同じにしないTを排除していない。未棄却グラフの連結成分数で64を超える例は0。一般の5積不可能とは主張しない。[OpenAI 算術テンソル幾何学の無符号切断式](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6833-L6843) はアーベル符号の仮定があり、非線形なこの折り込みの価格をpaidに換算していない。

## 実行と記録

Linux, Python 3.12.16, NumPy 2.3.5, KickMix 1.0.0, GCC 14.2。乱数なし。各メインPID 6（隔離実行）。実行済、稼働中の重複なし。私有親と保存済みスクリプトに対し下記を順番に実行。D89b は1件ずつハッシュ確認して再開可。

```sh
g++ -std=c++20 -O3 -march=native strict_d54.cpp -o d54x
for k in 89 89b 89c; do
  env OPENBLAS_NUM_THREADS=1 PYTHONPATH=vendor nice -n 17 python -Bu strict_d$k.py || break
done
```

| strict_d*.py | SHA-256 | wall/親CPU 秒 |
|---|---|---:|
|89|32ff4d38cae53fd774fd5288db8c7c773026eb6433570fa09aeadfa405eb18a3|1.656/1.654|
|89b|6b7ab6e1ef744a775ddc2beebf30ce14a58fb8817a67c9e976a3cdc23eb595ef|30.001/2.012|
|89c|b05c31c336cdee668595dc1250eb57f693521b403363dfff58a2aaa00a5fe488|0.382/0.382|

D89b 別途 C++ 子 user 27.964 秒。補助 strict_d54.py `980c3b86347774ce46fcacd14ab08ef69be996ac382764e4ca6c91bdf04ac5a1`、strict_d54.cpp `43ae97fb5440d50814f0cf957e314a21d384de2f136555d7432c15964a7066a2`、strict_d58.py `d20160e0f37236b6f3cd09f5fb7b28d1a29cceda94cb7509e7f6d590c96349c2`、d30.json `70df8f1a3159d58468429882c7e4cf229403688094303fb6ab94c78d1da6b6f1`。結果表D89 `8cf29afabc8a63d6a7152be92eab3241158cc381fb6e7cfacc73ac6b7e62e57d`、D89c `b37e7e683d54bfd204eafc94d9e059ac344c4dd3a0d35349b972a2726b90a202`。原票D89b `f957410521794dd8cac4da20a6d3125da9fc0e20a21ab7dbe6f74330123f8c00`。次は S/G と2つの行の規則を同時に変える。
