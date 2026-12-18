# ATGの切断不等式をD1560の配線探索に使う

> [最新の 2 出力検査、55 積の共同変更、反例](suffix-joint13/README_ja.md)。直近の採用版は[逆平方根 1,386.140625 と化学 3,156](joint-q7-bank5/README_ja.md)。前版は[化学3,156・逆平方根1,386.390625](verified-3156-qrom/README_ja.md)を参照。このページの実験は更新前の比較親に対するもの。

[研究ノート](README_ja.md) / [実験台帳](EXPERIMENT_LEDGER_ja.md)。比較親 D1560、KMB SHA-256 `5b16f31a32f9e3d1272e9c76d3a7c321c5cc90ca4b5549471baf299c9d480efa`、36Q・33回転・期待1,386.765625 paid。**新しい採用KMBは未確認。以下は探索の枝刈り、反例、物理配線候補の記録。全回路最適性は主張しない。**

## 1. 原論文から何を使うか

[OpenAI原論文の固定TeX：切断とrank](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L433-L454)は、独立な共有指標の積を切断すると、行列ランクが切断を跨ぐ各指標の次元の積になると述べる。[二誤差つき切断ランクの定理](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L457-L473)は、Y=Z+G+E、整数化尺度b、Gが成分ごとに2^qの倍数、相対Frobenius誤差εの条件のもとで、

```text
rank(flat Z) ≥ (1−ε²) rank(flat Y)
              × (q−log₂(1+ε/√(1−ε²))) / (q+b).
```

今回の**整数・厳密・mod 2**への適用は b=ε=0, q=1。候補が所定の0/1指標表Yとmod 2で一致すれば、必要ランクrを下回れない。行・列の代表を合法入力から選び、以下の観測テーブルが実際に単位行列になる場合だけこの適用を行う。任意の異なる基底・中間係数への下界ではない。

- 正規化後の測定位相は ±1 のままmod 2に落とさず、その符号を決める0/1の係数を観測へ入れる。既に確定して利用可能な生測定ビット、残存補助線、後段で利用してよい条件は両側で揃える。未来の生コインを勝手に無料共有しない。
- 固定した共有状態のファイバーで、後段の値・復元・相対位相が区別すべき署名をσとする。合法入力を署名ごとに一点選び、行x、列σの表を T(x,σ)=1[σ(x)=σ] とする。必要署名N個なら、この小行列は I_N。追加k本の二値線だけが跨ぐなら T は高々2^k個の中間状態経由で因子化するため、rank(T)≤2^k。両方を合わせて **N≤2^k** が候補の必要条件。
- 読出しをアフィン式に限定する候補にはさらに、既存無料観測の張りで割ったGF(2)のrankを計算する。これは任意の非線形復号器には適用しない。次数・XOR証人も別のふるいであり、それを単に「ATGの二誤差定理」と呼ばない。
- [配置の輸送不等式](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L660-L668)と[共有指標の重み付き長さ](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L175-L193)は配置の比較に使えるが、KickMixの実行paidとは同じ量ではない。幾何は候補の順序づけに用い、物理幅・ゲート・測定補正および採点は実KMBで判定する。

## 2. 実際の切断と配線：L7361〜L7551

1. 認定KMBの現地表示におけるHMRはL7380(q27/b326)・L7386(q21/b325)。L7383は条件付きCZ、L7387はCX。報告の命令番号をそのまま使わなかった。
2. L7361の7座標上で3段多数決の中間t,u,vを実回路と全域照合。測定係数b325はt、b326は対象内で相殺、q7データ差はv。7座標は115/128語到達。q14,q9を固定するファイバーで(t,v)の4署名が現れる（合法入力101,213,143,31）。この共有情報だけを使う候補では、Y=I_4に対し1本の crossing labelでrank≤2。したがって1本配置は合成前に除外。別の生存情報を使う候補には同じ証人を無条件に適用しない。
3. L7387ではq21/q27の2本が空く。旧q7を読ませる配置で、入口36線の次数3以下の評価を10,511合法入力で消去した（rank6,858、証人3,118入力）。L7397のq7差はその外にあり、旧q7を再現する任意の2 AND＋アフィン配線のモデルを棄却。合成探索ではなく必要条件での棄却である。
4. L7397を合成内に取り込み、旧q7の個別復元を止める配置も調べた。q18の読出し条件はL7397とL7491の間で全入力上補集合。最初にAD、次に(1⊕A)Dの差が別時刻に必要。q27だけを直接正しく書く診断でも、b1704/b1705の位相係数差が291,085／488,080入力、L7551のq7復元差が779,165入力。正しい値を無料で書く診断は実装・削減に数えない。時刻ごとの観測をまとめてXORだけ渡しても契約を満たさない。

## 3. 実際の空き線を使う別配置：L4418〜L6519

- q24はL4418〜6519の各命令直前で恒等0、q7はL5824の書込み直前まで恒等0。単に未使用の線という意味でなく、全合法入力・生履歴を対象にした確認。
- L4587〜L4836の二段の出力更新は入口アフィン商で2方向。早い更新だけ保持して後段を無料で読み出す案は、後段生存線とb165/b172の位相係数まで自由に与えてもq33が商の外（22入力の証人）。二方向を各1積で持つだけでは節約にならない。
- q33の旧値を途中で戻さず、次に単独で読むL4847までに第1キャリーと第2の更新のXORを直接書く配置を検討した。しかしq12は先にL4713で読まれる。L4676直前の全物理線の二次評価（1,196合法入力、rank480）からq12更新は生成できない（証人150入力）。
- L4660の前段まで合成対象に移すと、q12には (1⊕s)λP4660 の混合項が必要（138,879入力で発火、sは量子線、λは実因子のXOR）。L4660・L4676・L4693の3積を2積に置き換え、L4713の読出しを維持する候補は、実ケアの次数3以下の空間外（10,649入力、rank4,432、1,848入力の証人、前処理0.364秒）。生HMR b164/b165と後段q33は別観測として保持。L4713の読出し自体やさらに前の生成を変える案は未検。
- 0.364秒は当該前処理の計測で、未測定の旧探索との高速化比ではない。枝を合成前に棄却できたことと、回路のpaidを削減できたことは別。

### L4713の読出しを吸収する試験（追記）

- 旧L4713の出口も固定せず、L4713〜4735でq12由来の差Fを追った。q3はL4715とL4724で同じFを受け相殺。L4729のCCXで差が残るのはq35側だけ。L4735を合わせるとq27に必要なのは **F·(1⊕q3@L4729)** であり、Fそのものではない。
- 前段の不足項Jは138,879入力で発火する。上記のマスクに通すとq27に69,497入力の不一致が残る（最小反例x=94）。b164/b165は不変だったが、後続のb166〜b172には独立の位相差が出る。L4837でq0の直接差は消える一方、L4847のq33に104,262入力、L4864のq27に52,174入力の不一致が伝わる。
- よって旧L4713の出口を外しても、この**マスクによる単純移送**は不採用。q12を物理的に移さないことと、後段の位相・データが同じであることは別。さらに異なるキャリー生成・測定順までの最適性は主張しない。

## 4. 読解の出典と残り

原論文は上記の固定TeXを該当式・証明まで確認。補助資料は別に担当を分け、本文の読了範囲を確認する。取得/確認途中の資料を全読了としない。

- [Zeta-walker 数論的テンソル幾何入門](https://github.com/Zeta-walker/math-notes)
- [Arithmetic Tensor Geometry Done Right](https://perelmanai.github.io/atg/book.pdf)
- [林祐輔：ATGとファインマン図](https://hayashiyus.github.io/books/atg-feynman.pdf)（公開PDF読み取りの別入口：[作者のGitHub](https://github.com/hayashiyus/hayashiyus.github.io/blob/main/books/atg-feynman.pdf)）
- [梅崎直也編：テンソル幾何ノート、Lean、実験](https://unaoya.github.io/tensor-geometry/)
- [takehirokishi 読解資料](https://github.com/takehirokishi/arithmetic-tensor-geometry)
- [kentoo8 ペンローズの図式記法](https://github.com/kentoo8/penrose-cards)

次へ進める条件：切断を選び直した候補で**実際の受渡し線と書込み時刻**を指定し、位相・復元・オラクル誤差を保った完全KMBで期待paidと公式費用の純減を測れること。数学上の棄却を実KMBの認定値と混同しない。

### 読解範囲の更新

| 資料 | 確認した本文・使う箇所 | 今回はしないこと |
|---|---|---|
| [OpenAI原論文](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex) | §2の切断、§3の輸送、§4の読み出し可能なラベル、[§17の複数のマスクを異なる観測点で扱う配線](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6448-L6632)、[付録Aの有限アーベル部分群の射影公式](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6991-L7039) | §17の漸近定数を36Qに移さない。付録Aのアフィン剰余類仮定を、AND／HMR後の任意到達集合に当てない。全証明の逐行完了とはしない |
| [岡本健太郎・数論的テンソル幾何入門](https://github.com/Zeta-walker/math-notes/tree/aba65268d6e11a6d3b635e06fdcb94042bbc93b1) | 日本語v5、214頁、TeX本文の本編1〜20章＋付録A–Dの対応箇所。§9のmod 2 minorと§17–18の応用案 | 英訳を重複して読まず、研究案を性能の証明として使わない |
| [Arithmetic Tensor Geometry Done Right](https://github.com/perelmanai/atg/blob/825b7bf33a6f3350139af589a95504cb11153941/book.pdf) | PDF126頁を取得、0〜17章の核・仮定を本文と照合。pp.38–46のreadability/transport、pp.47–50の配置LP | 全練習問題を解いたわけではない。配置LPを有料ゲート数の下界にしない |
| [林祐輔：ATGとファインマン図](https://hayashiyus.github.io/books/atg-feynman.pdf) | 作者公開PDF全28頁の本文を確認。pp.12–15の4点図は切断方向によりrank 2または4、pp.19–20の同じテンソルに対する配置変更 | 物理的伝播の長さや図形の導線費用をKickMixのpaidに換算しない |
| [Unaoya：数論テンソル幾何](https://unaoya.github.io/tensor-geometry/arithmetic-tensor/sec-copy-label.html) | 本文§1〜11。共有ラベル複写、輸送、境界flux。関連するLean例と[平均切断価格の和の反例](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-price-sums.html) | 別ノート全章・全96実験の再実行は未実施。反例があるので分岐の平均切断価格をpaid下界にはしない |
| [岸氏の読解PDF](https://github.com/takehirokishi/arithmetic-tensor-geometry/blob/a2a5043a1db4b1c3af31d5cf64eed05c6ffd8adc/Arithmetic_tensor_geometry_%E8%AA%AD%E8%A7%A3%E8%B3%87%E6%96%99.pdf) | 全10頁。算術誤差とノルム誤差、切断ランクが同じでも空間的評価が異なる例（pp.7–9） | 全切断rank一致を、同じpaid・同じ配置の証明にしない |
| [Penrose Cards](https://github.com/kentoo8/penrose-cards/blob/93296a493f745c761c0125748e69f6ae3a07e585/README.md) | 全11章・1,746行。縮約順と部分置換、方向積分、[二部切断の容量積](https://github.com/kentoo8/penrose-cards/blob/93296a493f745c761c0125748e69f6ae3a07e585/README.md#L1459-L1477) | 後段がXORだけ読んでも、個別値が測定位相・復元で観測されるなら短縮は不可 |

### §17を配線探索に移すときの判定

後段Aが $E\oplus\mu$ と $F\oplus\nu$ だけを読み、後段Bが別の縮約 $g(C,E)$ だけを読むなら、Aの直後に旧E/Fを両方復元する必要があるとは限らない。AとBの読出し宛先と時刻を別々に置き、Fを最後に必要とする点で先に解放し、EのマスクはBの直前にだけ解除する候補を作る。A/Bそれぞれに入口の共通側情報と確定コインを固定し、サフィックス観測の衝突がないこと、$\operatorname{rank} T\le\prod_e d_e$ となること、測定位相・作業線の返済・実命令での幅を別々に検証する。読み出し写像を変えたときは全関数を再観測する。同じ数の線で渡せても、実行paid純減は別の認定条件。

### 位相単位を混ぜない

二進符号Pの対象ビットzをz⊕fに変えると、符号係数の差は f·(P(z=0)⊕P(z=1))。もとの補正がm·Pのときは、この差に確定済みの生測定ビットmが掛かる。一般角では異なる。位相を整数単位・周期Mで記録する場合、

```text
Φ(x,z⊕f) − Φ(x,z) = f(1−2z)[Φ(x,1) − Φ(x,0)] mod M.
```

従って符号の計算式をそのまま一般角のキャンセルに使わず、実際の角度単位で比較する。アフィン符号化を変える場合も、共通側情報を固定したとき相異なる観測署名を持つ差分の集合Δに対し、符号化Aの核はΔと交わってはならない。後段が区別する情報を落とさない条件であり、これだけでpaidの節約を約束しない。
