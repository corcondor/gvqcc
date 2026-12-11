# 900Q DQIの位相を縮約する方法

`cb13a9ca` の平方根留数は、既存の振幅規格化と4,026点の零判定を引き継ぐため、同一条件でpaidは変わらなかった。零判定を含む位相区間は900Qの親の命令列で各点10 CCXと1 CCZ、静的に計44,286 paidを占める。以下の二つの恒等式はその区間と上流の規格化を対象にしている。 [900Q全回路の測定](WRONSKIAN_FULL_RESIDUE.md) · [位相区間の命令内訳](receipts/wronskian-phase-reduction/baseline-budget.json)

## 1. 半次数Bézoutとカラツバで振幅規格化を短縮する

有限体を \(K=\mathrm{GF}(2^{12})\) とし、ロケータを \(D=A^2+XB^2\) に分ける。\(D'=B^2\) であり、\(D\) が平方因子を持たなければ \(\gcd(A,B)=1\) となる。候補根 \(a\) を使わず \(UA+VB=1\) を求めておくと、単根 \(a\) では \(A(a)=\sqrt a\,B(a)\) なので次が成り立つ。

\[
\sqrt{N(a)/D'(a)}=N^\sigma(\sqrt a)\,[V(a)+\sqrt a\,U(a)],
\qquad P^\sigma(Y)=\sum_j\sqrt{P_j}Y^j.
\]

したがって平方根振幅を表すには、最大次数17のBézoutと \(N^\sigma(Y)[V(Y^2)+YU(Y^2)]\) の積でよい。積を偶数・奇数係数に二分すると、最大の35係数×34係数で、変数同士の体乗算スロットは通常の1,190からカラツバ1段で901へ減る。68個の固定点で評価・補間する方式なら体乗算は68スロットになる。固定線形変換、量子線の保持、逆計算はこれらの数に含まれない。既存の半次数Bézoutを平方根振幅まで融合する案である。 [先行研究、van Hoof §4.3・§5](https://arxiv.org/html/1910.02849v2)

最大次数で \(D,N\) を同時保持すると852Q、Bézout係数を別に置くとさらに408Qを使う。既存規格化を置換する際には、Euclidの更新行列を分子側に直接適用するか、不要になった係数の線を再利用する。保存状態96件中94件では \(D,N\) に共通因子があった。検証コードでは事前に約分したため、回路接続時には現行のパディング規則と逆計算に共通因子の処理を含めて計測する。CNOTなどの固定線形変換も命令数に入る。現行の全回路252,350,817命令から上限268,435,456命令までの差は16,084,639命令である。 [Euclidの行列で逆元を経由せず積を求める例、Khattar et al. §III.2.3](https://arxiv.org/html/2510.10967v2#S3.SS2.SSS3)

## 2. 根の全走査を剰余の最高次係数に置換する

\(N/D\) の有効な極 \(a\) は単純で、留数を \(w_a\) とする。\(f\) はトレース双対基底で表した公開マスクの補間多項式とする。\(Y=\sqrt X\) の座標では部分分数の根と留数がそれぞれ \(\sqrt a,\sqrt{w_a}\) に移る。絶対トレースは平方根写像で変わらない。従って \(d=\deg D\) として正確な位相は次式で求まる。\(N=0\) の場合の寄与は0である。

\[
\sum_a\operatorname{Tr}(f(a)w_a)=
\operatorname{Tr}\!\left(\frac{[Y^{d-1}]((f^\sigma N^\sigma)\bmod D^\sigma)}{\operatorname{lc}(D^\sigma)}\right).
\]

証明は \(f^\sigma N^\sigma/D^\sigma\) の \(Y^{-1}\) 係数を無限遠で比較すればよい。極 \(\sqrt a\) の寄与は \(f^\sigma(\sqrt a)\sqrt{w_a}\) であり、多項式部の寄与は0である。ユークリッド除算で残した分子では、分母の次数と先頭係数から右辺が得られる。\(D,N\) に共通因子が残っていても有理関数は同一なのでこの式で処理できる。物理回路のゲージではこれが \(U\) 側の寄与に当たり、元の70症候から計算する \(B\) 側の位相は別に残す。 [先行する平方根留数とマスクの基底変換](WRONSKIAN_PHASE.md)

根判定4,026点と、根ごとの振幅評価を消せる。\(\lambda_j=[Y^{-j-1}]f^\sigma/D^\sigma\) と置けば、残る位相は \(\sum_j \operatorname{Tr}(N^\sigma_j\lambda_j)\) なので、\(\lambda_j\) を量子線に持つ区間でCZと線形基底変換だけで付与できる。\(f^\sigma N^\sigma\) の積全体を生成・消去する必要はない。全 \(\lambda_j\) を同時に保持すると最大420Qを追加で使うため、少数ずつ位相を付与して消去するか、空いた線に格納する構成が要る。 [双対係数の計算コード](source/work/wronskian_phase/residues.py)

費用が残るのは、次数4094の密な公開多項式と次数35の未知の \(D^\sigma\) から \(\lambda_j\) を求める処理である。剰余の線形汎関数を転置積で直接計算する方法が候補になる。公開係数が疎な場合は必要な遠い級数係数だけをBostan–Moriで取り出せる。密な任意マスクでは全マスクとの内積が残る。掃引区間44,286 paidを全部置換した場合、体乗算1回を仮に42 paidと置くと、掃引だけで捻出できる比較予算は1,054積であり、追加の判定・消去もその中に入る。 [Bostan–Lecerf–Schost, ISSAC 2003](https://specfun.inria.fr/bostan/publications/BoLeSc03.pdf) · [Bostan–Mori, 2020](https://arxiv.org/abs/2008.08822)

## 3. 近似を使うなら公開側の選択に限る

公開マスクが独立一様で、近似復号による非零差分がマスクと独立なら、誤差とマスクの内積はちょうど半分の確率で1になる。有限体の値を少し変える場合でも同じである。公開データだけで二つの厳密な回路から安価な方を選べば位相は変わらない。未知の支持を近似的に求める場合は、候補の支持が35点以内で70症候をすべて再現することを確認できれば一意性を使える。量子データから得た判定を測定して分岐する場合は、位相保存と実行費を別途検証する。 [採点器の公開マスク生成と採点式](source/base/work/guarded-uncompute/prior/verify_submission_dqi.py) · [Khattar et al. §III.2](https://arxiv.org/html/2510.10967v2#S3.SS2)

900Qと件数102,400を固定し、誤り0件だった `cb13a9ca` のノートブックsaltを基準に採点式で逆算した。1件増えると同点に戻すため平均1,443.88 paid、2件で2,662.45 paid、3件で3,752.50 paidの削減が必要になる。 [基準の採点原票](receipts/wronskian-full/notebook.summary.json) · [逆算の原票](receipts/wronskian-phase-reduction/study.json)

公開マスクから70症候に対応する公開多項式を引いて零点を増やす方法にも上限がある。独立一様な4095語について、70係数のどの補正を選んでも \(t\) か所以上で消える確率は \(\binom{4095}{t}4096^{70-t}\) 以下である。補正をマスクごとに適応的に選んでも、全補正と全選択位置の和で上から押さえられる。\(t=150\) でこの上限は \(7.81\times10^{-12}\)。既に69点を省いた同じ1点11 paidの方式では、通常この方法でさらに省けるのは80点、880 paidまでである。この上限は70症候による補正と同じ点ごとのゲート構成に適用する。 [計算原票](receipts/wronskian-phase-reduction/study.json)

## 検証と再現

889Q版 `86c20e03` の保存済み中間状態96件に2種類ずつ次数4094以下のランダムな公開多項式を与えた。半次数Bézoutによる振幅と剰余係数による位相は、192件すべてで既知の誤りベクトルを使った位相に一致した。重み0〜35の通常のランダムな位置・振幅を各8件生成した288件でも両式の不一致は0件だった。新しい全KMBの生成・Native測定・公式採点はこの比較に含まれない。上流で \(D,N\) が壊れる既知の復元誤りも対象外である。 [検証コード](source/work/wronskian_phase/phase_reduction_study.py) · [原票](receipts/wronskian-phase-reduction/study.json) · [保存状態と採取元](receipts/wronskian-phase-reduction/seam_capture.zip)

リポジトリ内のこの文書のディレクトリで、既存の検証環境と同じPython依存関係を使って実行する。

```powershell
python -B source/work/wronskian_phase/phase_reduction_study.py receipts/wronskian-phase-reduction/seam_capture.zip source/base/work/guarded-uncompute/prior/verify_submission_dqi.py receipts/wronskian-full/notebook.summary.json phase_reduction_study.json
```
