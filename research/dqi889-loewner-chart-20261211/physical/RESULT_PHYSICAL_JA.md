# 二剰余類 Loewner 回路の実測

2026-12-11 JST。右側の35評価点にある階数1の行から、パディング済みロケータを片道4,142 paidで構成し、作業線49本を解放できました。分子生成と接続すると片道10,316 paidです。生の70症候から右側の35個の係数と次数を生成する再帰の中間部、および一般入力で正しい競技用位相処理の接続が未実装です。

対象は corcondor/gvqcc の研究ブランチです。開始時の [AGENTS.md](https://github.com/corcondor/gvqcc/blob/e8c0efccc5161a2bd80edd72807e845f06bdb637/AGENTS.md) と [Loewner の先行調査](../RESULT_JA.md) を基準にしました。幅は量子線の本数で、paid はこの実装で実行した CCX（Toffoli）ゲートの数です。古典制御付き Z と古典ビットの排他的論理和は paid に含まれません。回路バイナリの形式名を KMB と表記します。有限体は多項式基底の GF(2¹²)、剰余多項式は 0x1053 です。原始元2の35乗は β=299 です。

## 実回路と検証範囲

| KMB | 入出力と測定範囲 | 幅 | 命令数 | 1回あたりの実行 paid |
|---|---|---:|---:|---:|
| `raw_to_a` | 生の70症候から先頭35症候と剰余類 A の35評価値 | 840Q | 90,042 | 0 |
| `a_to_b` | 先頭35症候を保持し、A の35評価値を B の35評価値に変換 | 840Q | 178,224 | 0 |
| `loewner_phase` | 35×35行列の全14,700ビットに対するマスク位相。生症候と古典作業線を復元 | 840Q | 890,812 | 0 |
| `leaf_forward` | 生症候から最初のピボットを選び、B の1点における二成分の残差を生成 | 889Q | 272,925 | 631 |
| `leaf_phase` | 同じピボットで B の35点の残差を順に生成し、マスク位相を付けて復元 | 889Q | 641,230 | 4,934 |
| `right_carrier_scale` | 消費済み右35点で、階数1の行を表す各係数を公開定数倍 | 840Q | 4,690 | 0 |
| `left_carrier_accumulate` | 左1点の2成分を右側の行列で更新し、任意の内容を持つ出力線へ加算 | 96Q | 4,952 | 168 |
| `carrier_to_locator_ring` | 右側の35個の係数とパディング量からロケータを生成。環での乗算による比較実装 | 846Q | 102,650 | 6,984 |
| `carrier_to_locator` | 同じ入力からモニック性を使って零点パディング。パディング量を保持 | 846Q | 97,772 | 2,464 |
| `carrier_to_clean_locator` | パディングを行い、パディング量を消去。全49作業線を解放 | 889Q | 101,261 | 4,142 |
| `numerator` / `numerator_inverse` | 先頭35症候と分子の変換。ロケータを保持 | 840Q | 各1,947,646 | 各6,174 |
| `clean_locator_phase` | 右側の35個の係数と次数からロケータ・分子を作り、840ビットの係数マスク位相を付けて復元 | 889Q | 4,098,654 | 20,632 |

`clean_locator_phase` の最初の10,316 paidがロケータと分子の生成、その後の10,316 paidが逆計算です。中央の係数マスク位相は0 paidです。14,700ビットの Loewner 行列マスク、840ビットの係数マスク、および競技用の49,140ビットの誤りマスクは、それぞれ異なる線形汎関数です。

独立した C++ の KMB 再生が10,616回、Native KickMix 1.0.0 が同じ入力集合で各10,616回（seed 37 と217）です。各命令のバイナリ位置を読み取る C++ 実装と Native の原票は値、作業線、位相、公開マスク、paid で同一でした。誤りは各軸0件です。生成器と独立した有限体演算で入力と正解を算出しました。

- 競技の入力形式に従う試験は重み0〜35を各8件で計288件です。剰余類との支持点の重複173件、最初のピボットが零の93件、最初の右向き残差の第一成分が零の34件、最上段の右側残差では第一成分が零の4点を含みます。#661 の $P=X^{35}+1$ も含みます。
- `leaf_forward` は全4,096通りのピボット値を含む4,512回で、射影座標の二成分、零を零に写す逆元処理、および選択ビットを確認しました。`leaf_phase` は各右評価点の二成分への任意の局所マスクを回路内で適用しました。
- `loewner_phase` の72回は重み0〜35を各1件と任意の70語を36件です。期待位相は元の Hankel 行列を両側から直接縮約して求めました。行列の任意のマスクを受け取り、公開マスクを回路内で評価値へ引き戻します。古典作業ビットは840本です。
- 288件についてパディング後の $N(x)/(xP'(x))$ が全支持点の振幅と一致し、元の70症候が復元できることを有限体の独立実装で確認しました。49,140ビットのマスクは公式評価器と同じ原始元2のべき順にし、その位相の一致も有限体実装で確認しました。競技用マスクを使う全KMBの実行は0回です。

## 最上段の右側だけでロケータを取り出せる理由

元の制約ベクトルを $c=(1,T)^t$、左側の転送行列を $D_A$ とします。右側の消費済み点では、任意の正しい右転送の一行が $v\,J(D_Ac)^t$ と一意に表されます。ここで $J$ は二成分を交換し、$v$ は行の階数1表示に必要な一つの係数です。$D_Ac$ の第一成分が零の場合にもこの表示が成り立ちます。標数2では

$$
J(D_Ac)^tD_A = \det(D_A)(Jc)^t.
$$

B 上では $\det(D_A)=X^{35}+1=\beta+1$ が公開定数です。したがって結合後の分母列の値は $(\beta+1)v$ です。右側35点の分母列だけで、次数35のモニック項が既知のロケータを補間できます。最上段で左側35点の結合を生成する必要がなくなります。

シフト付き弱 Popov 基底の行を、それぞれの先頭列で番号付けします。列の重みは分子側1、分母側0とし、同じ重み付き次数では右側を先頭列とします。真の関係 $(R,P)$ は $\deg R<w=\deg P$ なので、先頭列は常に右側です。異なる先頭列を持つ基底行の線形結合では、最大の重み付き先頭項は消えません。そのため $(R,P)$ を生成する右先頭列の基底行の重み付き次数は $w$ 以下です。次数上限35の非零な関係では、Vandermonde の分離性から分母が真の支持点すべてで零となるので、重み付き次数は $w$ 以上です。先頭係数を1に保つ更新では、この基底行の分母が真の $P$ です。この固定された**出力列**は重み0〜35すべてで同じです。内部のピボットと次数遷移は入力で変わります。検証用の逐次補間でも右側の行は288件すべてで同じでした。

## パディングと作業線

モニック $P$ の次数を $w$、パディング量を $s=35-w$ とします。B 上の値から補間すると $P\bmod(X^{35}+\beta)$ が得られます。$s>0$ では $\deg P<35$ なので、35語の係数を $s$ 個巡回移動したときに折り返す非零項は先頭係数1だけです。$s=0$ では、既に補間で $\beta$ が定数項に加わっています。どちらも定数項を1回補正すれば、$X^sP$ の下位35係数になります。これにより制御付きの体乗算を取り除き、比較実装から4,520 paid減りました。

真の支持点は非零なので、$s$ はパディング済みロケータの零点の重複度です。各係数が零かどうかを作業線に一時記憶し、初めて非零になる位置を6ビットへ排他的論理和で加えます。先頭の論理積を入れた場合と外した場合の2回を用い、借りた症候線を元に戻します。この消去回路は1,678 paidです。位相処理の入口で `q0..419` が逆順の分子係数、`q420..839` がモニック項を除いた逆順のロケータ係数、`q840..888` がすべて零になります。戻りでは同じロケータからパディング量を再計算します。

## 統合の予算と未実装の区間

[未採用V2 bdbf9eb3](https://github.com/corcondor/gvqcc/blob/ba403e56fd10ba6f2edc76077a619e28fbf62b2c/research/dqi889-packed-dual-v2-20261211/RESULT.md) の位相部184,625 paidを、すべての重みと特異次数へ同じ費用で一般化できると仮定します。そこにパディング、作業線の解放、分子生成を往復して20,632 paidを加えると、既知分は205,257 paidです。

| 同じ全回路での想定目標 | 生の症候と右側35係数・次数を結ぶ区間に残る片道予算 |
|---|---:|
| 315,000未満 | 54,871 paid |
| 300,000以下 | 47,371 paid |

生症候からの最初の1段は物理的に検証しました。ピボットの準備が577 paid、B の1点への二成分の移送が54 paidです。残る再帰全体の paid は未計測です。B の残差を2語ずつ格納すると、保護する35症候と合わせて105語、1,260Qになります。これは単純な格納方式に必要な幅です。右側の35個の係数と6ビットのパディング量まで可逆に生成し、その履歴も逆計算する方式を889Q内で実装する必要があります。診断用 `leaf_phase` をそのまま繰り返しても、次段に残差が引き継がれません。

位相入口の論理的な配置と作業線の解放は実証できました。V2 への実際の接続、全DQIのKMB、Native による競技用位相の検証、および公式 `default` と `notebook-verification` 各102,400ショットは未実施です。V2 には全重みで誤りがあるので、184,625 paid は条件付きの予算計算にのみ用います。

## Lean と先行結果

[Loewner.lean](lean/Loewner.lean) では二剰余類からの Loewner 行列と Hankel 行列の可逆な左右変換と階数保存、35症候の漸化式と一意性、零点パディングと零点の重複度、分子の上位係数と分子変換の可逆性、階数1転送、ゲート列の逆順による復元を形式化しました。Lean 4.35.0 の GitHub Actions で23件の定理をカーネル検証し、公理一覧を照合しました。同じコミットで KMB の全ハッシュの再生成、C++ 再生と Native の照合も成功しました。[CI 48752497188](https://github.com/corcondor/gvqcc/actions/runs/48752497188) · [Lean 原票](evidence/lean.log)

前提は標数2の体、互いに交わらない評価点集合、および各定理に示す根や次数の条件です。物理KMBの意味は独立再生と Native で確認しました。再帰全体のゲート意味論と計算費用の証明は対象外です。

- [#213](https://github.com/corcondor/gvqcc/pull/213) と [#676](https://github.com/corcondor/gvqcc/pull/676) の転置中間積とモニック三角更新を再利用し、35症候から分子を生成する同じ147積の構成をこの配置へ結線し直しました。命令数を最適化していないため、命令数は #213 の302,898に対して1,947,646です。
- Hankel の階数と真の重みの一致は [#339](https://github.com/corcondor/gvqcc/pull/339) で証明済みです。今回の Lean は実際の二剰余類の評価値の式から Hankel 行列への可逆な左右変換を証明します。[#339 CI](https://github.com/corcondor/gvqcc/actions/runs/46173842856)
- [#625](https://github.com/corcondor/gvqcc/pull/625) の行列積と [#668](https://github.com/corcondor/gvqcc/pull/668) の特異な剰余環上の階数1積は、前提と出力配置が異なります。今回の右側35点では既知の行列式を利用して分母列への転送を省略できることを測定しました。[#668 CI](https://github.com/corcondor/gvqcc/actions/runs/47828711797)
- [#661](https://github.com/corcondor/gvqcc/pull/661) と [#676](https://github.com/corcondor/gvqcc/pull/676) にある固定次数列の反例を踏まえ、特異点や零ピボットを含めました。回路のピボット選択・パディングは量子線で制御します。[#661 CI](https://github.com/corcondor/gvqcc/actions/runs/47801734708) · [#676 CI](https://github.com/corcondor/gvqcc/actions/runs/47884423806)
- Neiger・Safey El Din・Tran の §5.4 は、既知の行列式と補間関係を使って評価値を補う古典手法です。Bostan・Lecerf・Schost は転置中間積の根拠です。[Cauchy 補間論文](https://arxiv.org/html/2609.21051v1) · [転置原理の論文](https://cs.uwaterloo.ca/~eschost/publications/p33-bostan.pdf)

## 再現

KMB の実バイナリと非圧縮ハッシュは [kmbs.zip](evidence/kmbs.zip) にあります。[build.json](evidence/build.json) に幅・命令数・paid と各 SHA-256、[summary.json](evidence/summary.json) に配布 ZIP の SHA-256、[replay_receipts.zip](evidence/replay_receipts.zip) に入力、C++ と Native の各ショットの原票があります。Python 3.12、KickMix 1.0.0、NumPy、C++17 を使用します。

~~~sh
cd research/dqi889-loewner-chart-20261211/physical
python -m pip install kickmix==1.0.0 numpy==2.4.1
python generate.py build
diff -u evidence/build.json build/build.json
python fixtures.py build/fixtures
g++ -O3 -std=c++17 -Wall -Wextra -Werror replay.cpp -o build/replay
build/replay build/clean_locator_phase.kmb build/fixtures/clean_locator_phase.bin
python native.py build build/fixtures build/native-37 --seed 37
python native.py build build/fixtures build/native-217 --seed 217
cd lean
lake exe cache get Mathlib.Algebra.Ring.GeomSum Mathlib.Algebra.Polynomial.FieldDivision Mathlib.LinearAlgebra.Matrix.Rank Mathlib.LinearAlgebra.Vandermonde Mathlib.Tactic.FieldSimp Mathlib.Tactic.Ring
lake env lean -DwarningAsError=true Loewner.lean
~~~
