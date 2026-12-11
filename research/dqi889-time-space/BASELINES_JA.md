# 基準回路と競合する手法

調査時の main は `e8c0efccc5161a2bd80edd72807e845f06bdb637` です。`AGENTS.md` の blob `69c579cadae50cf5a500fd2411d8bd0dec1e9af4` は、889Q以下、両saltでそれぞれ平均315,000 paid未満、各102,400件で全誤り0を第一段階に指定しています。285kの記述との優先関係は最上段の所有者指示を適用しました。 [固定した AGENTS.md](https://github.com/corcondor/gvqcc/blob/e8c0efccc5161a2bd80edd72807e845f06bdb637/AGENTS.md)

## 全回路の系統

| 系統 | 確認できた実測と適用範囲 |
| --- | --- |
| 315k台の四チャート系統 #680 | 親 `7c819f9f` と改変 `6da361bb` は900Qです。同じ通常512件の独立再生では315,802.9648から315,778.9648 paidへ下がり、どちらも誤り0件でした。強制重み128件では双方に70件の誤りが残りました。 [#680](https://github.com/corcondor/gvqcc/pull/680) |
| 315,072 と現行公開用バンドル | #676 には315,072系統を再現できていないとあります。#681 は公開用バンドル本体・元の原票・全体SHAが未回収の状態です。ここで照合できた範囲では、正常315k系統の同一親SHAから今回の新規部品を接続し、幅と費用を測る根拠が揃っていません。 [#676](https://github.com/corcondor/gvqcc/pull/676) · [#681](https://github.com/corcondor/gvqcc/pull/681) |
| 889Qの既存完全経路 `6ebfd9a4` | 両saltそれぞれ102,400件の既存原票では平均334,133.8900と334,133.5581 paid、記録上の全誤り0件。現セッションは記録を照合しました。再計測や改善値の算出は行っていません。 [回収と原票の監査](https://github.com/corcondor/gvqcc/tree/6967ca4bf4277c1a37a27ed5837f2f1a7c882307/research/dqi-6ebfd9a4-reference-audit-20261211) |
| 889Qの短縮系統 `61c77130` | mainの原票集計では204,800件で位相誤り14,101件です。費用帯と物理分岐条件を同一視できません。別の短縮版の空差替えでは位相誤り20→22のため、接続箇所を示す診断に留まっています。 [AGENTS.md](https://github.com/corcondor/gvqcc/blob/e8c0efccc5161a2bd80edd72807e845f06bdb637/AGENTS.md) · [短縮分岐の差替え診断](https://github.com/corcondor/gvqcc/tree/fc722e25dd39f9418a9a9d969076451c552767c9/research/dqi889-short-splice-diagnostic) |
| packed-dual V2 `bdbf9eb3` | 未採用の889Q全KMBで920,529 paidです。独立した全重み256件中104件、次数落ち256件中142件に位相誤りがありました。位相側184,625 paidは条件付き予算の比較に使いました。元の補題9件は今回Lean 4.35.0で再実行しました。 [V2固定記録](https://github.com/corcondor/gvqcc/blob/479045b1305a7d078c02d87d922925f3a2bc8a03/research/dqi889-packed-dual-v2-20261211/RESULT.md) · [再実行ログ](receipts/packed-dual-lean.log) |
| Loewner 二剰余類チャート | 70症候との線形同型、Hankel階数、商の一意性、保護した35症候を先行研究で確認しています。明示行列を使うマージは先行モデルで最大289語、平均2,937.74積相当です。量子幅やpaidの下界を示す数値ではありません。今回の商抽出は同じ最小分母を級数で計算します。 [固定チャート記録](https://github.com/corcondor/gvqcc/blob/ba403e56fd10ba6f2edc76077a619e28fbf62b2c/research/dqi889-loewner-chart-20261211/RESULT_JA.md) |

`6ebfd9a4` への既存CRT移植の試行は、8入力・104内部点を観測しても既知のロケータ境界を同定できませんでした。今回の回路も $S_1,\ldots,S_{70}$ と商が見える独自の境界です。照合したチャート間での同一基底・量子配線・位相付き逆写像が揃うまで、既存回路から費用を直接差し引く計算はできません。 [CRT接続監査](https://github.com/corcondor/gvqcc/blob/1104a004731884fdbaf464c3de73de3591306065/research/dqi-adjacent-eea-wronskian/CRT_ADAPTER_STATUS.md)

## 部品とアルゴリズム

| 既存成果 | 今回との関係 |
| --- | --- |
| #213 の転置中間積 | モニック分子の三角更新は840Qで147積、6,174 CCXです。ロケータ抽出の測定値と混算せず、位相接続費用の計算に使用しました。 [#213](https://github.com/corcondor/gvqcc/pull/213) |
| #300 のインプレース除算 | 非零の最高次係数を持つ除法で、代表形は870Qで4,386→2,370 paidです。今回は同じ配列に格納した商・余りからの逆除算を、次数列ごとの $P,N$ 展開に使いました。 [#300](https://github.com/corcondor/gvqcc/pull/300) |
| #303 の可変次数半GCD | 889Qで級数逆元一回55,836 CCX、最初の格納段は900Qで102,180 paid、Lean 138件合格です。先行の半GCD全体モデルは最大142語でした。今回の最初の格納段102,284 paidは889Qです。命令数、入力順、補助線の配置が異なるため既存テープとの等価差替えは検証していません。 [#303](https://github.com/corcondor/gvqcc/pull/303) |
| #339 の正確なHankel階数 | 重みが先頭の最大非特異小行列の次数と一致することと、残差が零なら全支持点でロケータ候補が消えることを証明しています。下位の小行列がすべて正則という仮定は不要です。 [#339](https://github.com/corcondor/gvqcc/pull/339) |
| #625 と #668 の特異点での転送 | #625 の4+5の重み付き転送は864Qで2,688→2,646 paidです。#668 は二次拡大体のCRTによる階数1の特殊化で2,604 CCXまで下げています。#668 の値は独立ゲート列に対する測定で、今回のローンの計算と別の入出力契約です。 [#625](https://github.com/corcondor/gvqcc/pull/625) · [#668](https://github.com/corcondor/gvqcc/pull/668) |
| #661 と #676 の反例 | #661 は固定線形射影の衝突と $X^{35}+1$ の特異次数列を示します。#676 は次数列を常に直せる固定Möbius変換がない例を記録しています。今回の試験は $X^{35}+1$ と先頭零を各重みで強制した入力を含みます。 [#661](https://github.com/corcondor/gvqcc/pull/661) · [#676](https://github.com/corcondor/gvqcc/pull/676) |
| #671、#672、BMブロック履歴 | #671 の位相部の202,043→190,871 paidと#672の射影スケールの共有は、既にV2で類似の効果を狙っています。追加で全額を控除できません。BMブロック履歴は零でない定数係数から過去の情報を再構成し、889Qの局所部品を実測しています。生症候からの制御履歴は別途必要です。 [#671](https://github.com/corcondor/gvqcc/pull/671) · [#672](https://github.com/corcondor/gvqcc/pull/672) · [BM履歴の固定記録](https://github.com/corcondor/gvqcc/blob/7c1d91ce10bacd38e8db039a7002379f086def66/research/dqi889-bm-block-history-20261211/README.md) |

公開研究では Cauchy 補間の評価領域における再帰と、領域効率のよい古典多項式演算の候補を確認しました。前者には階数と評価点の条件、後者には積の費用モデルが付きます。回路上での条件分岐、退役語の値の返却、測定位相の補正は個別に実装しました。 [Neiger ほかの有理関数復元](https://arxiv.org/abs/2609.21051) · [Giorgi ほかのインプレース多項式演算](https://arxiv.org/abs/2002.10304) · [DQI の検証可能な回路設計](https://arxiv.org/abs/2510.10967)
