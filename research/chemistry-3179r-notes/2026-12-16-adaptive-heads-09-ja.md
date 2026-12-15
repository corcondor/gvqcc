# 化学 ANGLE 探索 09：切断階数で中間10バンクをふるい、前段の基底を変える

親は [3,173 paid/passの認定版](https://github.com/corcondor/gvqcc/blob/53fb475b8e6d7c3985549d6b68439b9ba918e4fb/research/chemistry-3179r-notes/2026-12-16-adaptive-heads-08-ja.md)（`bd1e8a4eb9c7b9859dc933f732e75a8a4d308c64563d1a3906fcbf7d7749779c`）。公式全体費用242,322,835.0805424。目標は3,170未満。以下の結果は候補選定と限定モデルの反証で、この時点では新しい認定スコアではない。

## 再利用した根拠と、使わない解法

- [Motlagh–Pocrnic, Halving the cost of QROM, v1](https://arxiv.org/html/2605.20334v1) の本文 I–III と付録 A/B を通読。§II.3 の差分ロードはこの親が既に実行している。付録A Eq.(9)を N=1219, b=30、82作業線の全整数許容組に代入すると公表方式の最良は912 Toffoli（λ=8、μ=10、dirty 70・clean 8）。35ビットなら1077。この公表構成の置き換えは200前後の親に勝たない。これは一般 QROM 下界ではない。
- [Boyar–Find v3](https://arxiv.org/pdf/1407.6169) は多出力ΣΠΣの枠と一般回路の区別を参照。ランダム関数の定理を到達状態の下界に直接流用しない。
- [Qaggle v2 §III.3.4、§III.3.7](https://arxiv.org/html/2610.23832v2)、[DFTHC-SOS Appendix B.7.b](https://arxiv.org/pdf/2502.15882v1#page=27)、[MBUndo Thm.4.1](https://arxiv.org/pdf/2611.02345#page=12) は価値・位相・幅・全体費用の境界条件に使用。[Arithmetic Tensor Geometry 2026-12-11](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf) のガウス切断節は切断幅の考え方に使用したが、非線形paidに原論文の価格を直結させていない。
- GitHubの先行実装は [0ff839e0 の Chemistry 再現](https://github.com/corcondor/gvqcc/tree/0ff839e056202daefc83f684b2f5e503ac655a67/research/chemistry-3179r-backup)、[86c0abc6 の head_search_source.zip](https://github.com/corcondor/gvqcc/blob/86c0abc609312096758b111f88ef4341ef098e4c/research/c45_3215_to_3200/head_search_source.zip)、[06ae25d3 の joint-equation README](https://github.com/corcondor/gvqcc/blob/06ae25d3f9cb9bae06e3d87a285d1cde00987251/research/chem-joint-equation-redo-20261213/README.md) を参照。論文全ページやGitHub全枝を読了したとの主張はしない。

## 1. 3→2積の、切断を通すだけでは不十分

低住所 x∈F₂⁴、高住所 y の切断で、特殊3低面を除いた76完全行をとる。前段関数は対象範囲で \(a(x)\oplus b(y)\) 型。1積の二重差分 \(\Delta_x\Delta_y\) の行列階数は≤2。出力方向が \(s_i+s_j+s_h=0\) の3積を2積にすると、少なくとも2つのペアXORがこの階数を通る必要がある。

中間10バンク（2,3,4,6,8,9,10,12,13,14）についてこの条件を満たしたのはBank 9の3積だけ。PC（0始まり）19687 `CCX q1 q2 q12`、28711 `CCX q0 q1 q16`、30495 `CCX q49 q4 q12`。３ペアの階数は2,2,4。特殊面の自由度11を戻すと両候補はそれぞれ6向き×2,048通りの片因子に対し、他因子の正確な連立式で解なし。該当領域の前段固定は保持している。

一般化として同じ10バンクの71,562ペアを走査。階数2の2,688件に対して持ち上げの必要条件
\[
 p_i+p_j+a_0b_0\in V+a_0K+b_0K+K\cdot K
\]
（\(V\) は前段の評価空間、\(K\) は完全行への制限の核）を検査し、全件外れた。約4.97秒。階数1以下のペア、前段を書き換える方法、動的に作った追加積を後で使う構成はこの証明の外。検査の対象と定義を変えたので、旧探索との一律の速度倍率は主張しない。

## 2. 出力商空間の次元予算で、元の辞書外まで探索

正規低面で必要な列空間をT、固定した部品をF、候補q積の軸をWとする。固定部分を商に取った現行モデルで
\[
 \dim\left((W+T+F)/(T+F)\right)\le 2q-\dim\left((T+F)/F\right).
\]
1積は、低座標と出力方向が作る単純テンソルを最大2本持つ。Bank 3/4/8/9/10/12/13のまとまった39積では38積を仮定すると右辺は1。したがって全候補の外部方向は共通の1軸以下。2本の単純テンソルが同じ出力方向なら、外部像が等しい場合はその和がT+F内部の単純テンソルになり、片方の像が0でも同様に内部のアンカーが得られる。このため元のD辞書外まで拡げても内側の出力方向を列挙すればよい。Bank9は159,129外部方向を調べ、内部不足69方向に対して候補の代表本数は最大39、通過0。他6バンクも通過0。Bank 2/6は単純階数、14は外部余裕0で棄却した。この切断で固定部品を境界外まで変える方法や、因子に既存の混合積を使う方法は棄却していない。

## 3. チップの内容を変えて再検査

Bank 9の `PC30495` を消すため、低面x=13でPC 5069/5140/5206/5272の4作業値を各yで任意の4ビットに置き換え、30出力への共通アフィンファンアウトも変更した。全76アドレスにまたがる同一写像を連立し、366,497節点、7.4秒で解なし。旧コードの固定チップ空間だけでの棄却より強いが、後段の各積の係数までは変えていない。

## 4. Bank 0の別境界（まだ候補）

128Q、任意35 dirtyを固定。定数込み87の前段候補では28早期対で位相アンカー事前検査が通ったが、係数生成の最初のrank32で具体的な積が出なかった。これは位相以前の生成問題。次に q47=`q4 AND q6` を十分遅らせ、初期低部6方向＋高部88方向に切り直した。q47を使わない54混合積から27対を選び、混合積順50まで遅らせたときに定数込み94以下のデータ切断が通った。幅だけの合格で、位相アンカー候補47本は固定順の厳密切断で最初の1本が残らず、KMB不採用。新しい方向は、測定後に到達する既成積と、前段の4本同時再基底を使うこと。旧Bank3 PC6+10だけの2本マージを同じ条件で再実行しない。

## 再現用エントリ

```sh
python -B -u triple_face3173.py tri_face_result
python -B -u facegraph3173.py facegraph_result
python -B -u chipsection3173.py chipsection_bank9_full 5000000 9
python -B -u partplanes3173.py partplanes_result
python -B -u partplane_outside3173.py outside_result
python -B -u v0_deferred3173.py
```

原票・正確なコードは保全。公開先に非公開のKMB、表データ、試験原票の本体を含めない。
