# D46–48｜中間ラベルの挿入と、小入力の符号化を壊す最初の場所

親は [D19i](https://github.com/corcondor/gvqcc/blob/9fc9ccaaa01fdf252ac15948f3d4ba11112afa14/research/invsqrt-astra-notes/2026-12-16-bd33a6d3-d19-reverse-five-angles-ja.md)、SHA-256 `bd33a6d3e79f34871095017bd8af452a60fbd4ed3ed39869e708a8c3fa7ca5bb`。宣言込みの KMX、1 始まり。36Q、33 一般角、全体 1391.9375 paid、期待費用 58654.018456。1 個の無条件積の純減なら費用は 36 減るが、1390 未満には 1.9375 超必要。**今回は全て制限モデルで棄却。新 KMB なし。全体差分は 0、公式再実行なし。**

## D46｜4 読出しを変換の途中にも挟む

[D44 の 26 命令と 4 点反例](https://github.com/corcondor/gvqcc/blob/1ddda02c96591da2f39f0682165917aec4504e50/research/invsqrt-astra-notes/2026-12-16-bd33a6d3-d44-d45a-cross-scale-three-products-ja.md) は第 2 読出し自体には当たるが作業線を解放できない。[D45c の射影下界](https://github.com/corcondor/gvqcc/blob/5dc6722b3322ca13c10dfb378928bb8fba909707/research/invsqrt-astra-notes/2026-12-16-bd33a6d3-d45bc-conditional-cut-ja.md) はその 1 行を維持する場合。ここでは読み出す順と、途中の二つのラベルも変えた。

[16001,16199) の 11 CCX に対し、q13,q17,q14,q28=(s,h,C,D)。k=0,…,10 は 4^k ≤ X < 4^(k+1)。階級マスクは順に 682,409,7,120。代案は次の変換。P=136, Q=128。bP,bQ は記号で、確定した物理ビットではない。

```
CCX q13 q17 q15               # P
CX q15 q14 ; CX q15 q28
HMR q15 bP ; CZ q13 q17 if bP # 中間 143,240
CCX q14 q28 q15               # Q
CX q15 q14                    # 最終 15,240
HMR q15 bQ                    # bQ 補正は別途必要
```

前段、P保持、中間、Q保持、後段の 5 時点。作業枠は q15,q18 の順に 2,1,2,1,2 本。L16017,16026,16131,16154 の回転が読む値の payload 一次係数を D45c のまま保存し、回転と符号の追加費をいったん 0 とする緩和。条件は各時点のラベルと保持中の積の任意の XOR。更新は 1 条件×（入力の一次式＋残る作業値）、任意の無償アフィン基底変換。k=0 は一次係数を同定できないので k=1 と同一にして課さない。

後ろから作る。既に張った応答空間を V、必要な行を足した空間を W とすると、残る積数 n に対し dim(W)−dim(V) ≤ n。等号の時、これ以降の新しい応答は必ず W 内。現在の応答と未観測の単位行から張る K に対し、使える各 g で g K を掛け、階級共通成分を引いた像が W に入るものだけ K に加えて反復し、最大に緩めた閉包でも届かない枝を落とした。元の一次係数モデル内の必要条件で、一般の非線形 payload には使わない。

参照：[OpenAI ATG, Abelian codes, lem:code-digits](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6664-L6680) の射影増分、[eq:unsigned-cut-rank](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6822-L6846)、[Forney–Trott §V-A Theorems 5.1–5.2](https://arxiv.org/pdf/cs/0408038#page=12)。適用先は GF(2) の一次係数の符号。幾何価格をゲート数には換算しない。

|payload 積の上限|変換 2 込みの単純差|通過後の探索状態（延べ）|解|CPU 秒 / 実秒|
|---:|---:|---:|---:|---:|
|7|−2|7,347|0|5.06009 / 5.07871|
|8|−1|570,000|0|415.504 / 416.298|

どちらも設定上限には達していない。この途中表現では bQ 補正を考える前のモデルで候補が残らない。D44 の全 7 積多重集合や任意の演算順全体を閉じた、という主張ではない。

## D47｜1～15 の分割を 1 積減らせるか

固定版 [METHOD_828_JA.md](https://github.com/corcondor/gvqcc/blob/8f9198a0e9f03780a2f52b38c6ed58e7780b7acb/research/invsqrt-astra-notes/astra-50659ac5/METHOD_828_JA.md)、[search828.py の targetset812, tail](https://github.com/corcondor/gvqcc/blob/8f9198a0e9f03780a2f52b38c6ed58e7780b7acb/research/invsqrt-astra-notes/astra-50659ac5/search828.py)、[rows818.json](https://github.com/corcondor/gvqcc/blob/8f9198a0e9f03780a2f52b38c6ed58e7780b7acb/research/invsqrt-astra-notes/astra-50659ac5/rows818.json) の解法は、各組で元の 1 行を基準にし制御の補正を ab+αa+βb とする。異なる組には独立な補正ができる。今回外したいのはこの組を作る積。入力マスクは bit(X−1)。

```
L182 CCX q29 q5 q22    # q29=J=[1,63]、q22=[1,31]
L184 CCX q22 q4 q30    # I=[1,15]
L193 HMR q22 b7
L203 X q3 ; L204 CX q2 q3
L205 CCX q30 q3 q22    # P=I(1+x₂+x₃)
L215 CX q22 q31 ; L224 HMR q22 b8
...
L952 HMR q31 b18
L956 CCX q15 q18 q31
L960 CCX q14 q31 q29
L966 CX q29 q1
```

L6763 直前の q1 は、L961 直前の q1+q14+q29+q31（係数 0xa0004002）。L961 以後の CCX,CSWAP にその都度新しい独立記号を割り当て、HMR で値を 0 にしても、q1 には新記号が残らない。必要値は 63 行で 0x7ffffff800007f06。旧表の q30=1 の逆像を許しても、1,…,15 の q1 は各集合内で固定、0x7f06。上の時刻間の線形伝播と旧表の固定条件を変える場合は別問題。

L182,184,205 の各マーカーを組内定数とする。L247～854 で制御の第 1 因子は組内定数で、第 2 因子は奇数桁か偶数桁の片方に線形。L956,960 の引数を遡ると、組ごとの q1 は

    F = κ + c (ab + δ),    a: x₁,x₃,x₅ のアフィン、b,c: x₀,x₂,x₄ のアフィン。

実現可能性判定を緩め κ,δ も組ごとに任意。L205 だけ落とし 1～15 を 1 組にすると、X=2,8（偶数桁同一）と X=1,9（同左）でそれぞれ F が変化するため、両方の偶数桁で b=c=1。すると X=8,9 は奇数桁が同じなので F が一致すべきだが必要値は 0 と 1。この 4 点だけで矛盾する。

さらに 1～15 で a,b,c と最終加算項を 4 桁の任意のアフィン式に拡張しても、c(ab+δ) の異なる真理値 1,272 種のうち、目標との差がアフィンのものは 0。次に 1～63 で上の奇偶分離を維持し、旧 3 積を 2 積に組み替える。異なる F は 3,614 種。Jα,Jβ（α,β は独立な 6 桁線形形式）の 651 平面について、各組を独立に充足できる数は 0 組が 364、1 組が 148、2 組が 83、3 組が 56、4 組は 0。Jα, Jαβ の入れ子も、分割しない組で可能な α は x₄,x₅,x₄+x₅ の 3 個だけで、反対側を同時に満たす分割はない。元の 0x7807,0x7f8,0x7fff8000,0x7fffffff80000000 の 4 組は全て通る。63 点では q1 を親と同じにする条件であり、任意の後段再合成を排除しない。

## D48｜各ゲートの両方の引数を変え、小入力だけに新しい非線形性を作る

[Soeken, Determining the Multiplicative Complexity of Boolean Functions using SAT §II–III, 式 (2), (5)](https://arxiv.org/abs/2005.01778) の任意 XOR を両入力に持つ AND を利用し、今回は入力を二つの集合に切った。L205 の積を 0 としたデータ軌道を基準にする。I の外側で現在の積 m を uv+ℓ として保存し、I にだけ非アフィン差分を許す。W は定数および標的を除く生存線の線形包。CSWAP の二つの更新先はその XOR だけ利用可。u,v,ℓ∈W。

1. W の 2 次以下の空間を R₂ とする。外側で m=uv+ℓ なら mu=uv+ℓu∈R₂、同様に mv∈R₂。従って m を掛け R₂ を消去した写像の核から両因子を取れる。
2. u を固定し、v の候補を W で割った連立方程式から求める。核の定数を除き、u を Gray 順に動かして行列を差分更新。I 上の非アフィン差分の有無は特解と各零空間基底だけで判定できる。
3. 1,024 点の連続値と `np.random.default_rng(47).choice(3133452-1024,12288,replace=False)+1025`、raw=0、計 13,312 点。X>15 で零になる W の方向は I 上の定数だけで、基底化で失う新しい傾きがないことも確認。パネル矛盾は全域保存の反証になる。通過しただけでは認定しない。

L247–960 の 30 積のうち 16 は一般 2 次の差でも新方向なし。残りは L336,423,439,501,546,747,760,775,807,815,827,847,956,960。定数を除く核次元 2～16、調べた第一因子は計 94,230、外側を保存する因子平面は 15,366。**小入力で生存線とアフィン式の張る範囲外に出たものは 0**。L960 では既に q31 が非線形なので、その分も引いている。1 ゲートの直前の状態を固定した検査で、作業線の保持順を変えてからの再合成は別。

## 再現記録

既存の親と同じ環境。GCC 14.2、CPython 3.12.16、NumPy 2.3.5、KickMix 1.0.0。検査ソースと出力は内容ハッシュで別途保存。実行は順次低優先度。スクリプト共通部が読み込む 50659ac5 は基礎データ、試験対象は各スクリプトで別途ダイジェストを assert した bd33a6d3。

```
g++ -O3 -std=c++17 -march=native strict_d46.cpp -o d46
nice -n 17 ./d46 7 8 0 7 7 1300000
nice -n 17 ./d46 8 8 0 8 8 4500000
PYTHONPATH=vendor nice -n 17 python -Bu strict_d47.py
PYTHONPATH=vendor nice -n 17 python -Bu strict_d48.py
```

|検査|ソース SHA-256|標準出力 SHA-256（実行時刻等を含む原票）|
|---|---|---|
|D46 (7)|a58953cdec901efa2ea17838f23901c60a7408adc6daf3091661e2ad27584b37|e1f5fa0bc5f898f202b18e3bbc3ffdef6aefa25bfa42295f09307efaf0c22ab4|
|D46 (8)|同上|676eb71441d314b455591f2344ef0fb8a006b4fdaf51ca2b1cf25fac02113859|
|D47|b5fa63c69fd8c6b021ac50b4bde6a736e1c65fbf93461d15f7188e922e9ad21b|215ec80fd7a8409774997265c8340cd60c0e9ca15b269edaa5ee129700e16809|
|D48|64a16472de448f7c6065bba3f9ba23b57a715cc6d56907f4ab8a2341bb49e1fd|2c30a0c8f76e5c08b191c94027967ab8f181701800fe6af4963e7c36e02f7634|

実行時のローカル PID は順に 11,13,6,6、D47 CPU/実秒 0.53971/0.54089、D48 1.03510/1.03788。全て正常終了。再開する場合、同じ式・同じ 1 ゲート検査を乱数増量で繰り返さない。次に区別すべきなのは、早い時刻に消去された積を持ち越してもよい場合と、後の積の組合せ自体を先に作る場合。
