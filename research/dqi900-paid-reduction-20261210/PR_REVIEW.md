# GVQCCのPR #1〜#680 と再利用できる実装

GitHubで2026年12月11日（JST）に確認した677件のPRを、本文・変更ファイル一覧・head commit・mergeの状態まで突き合わせた。open 668件、merged 7件、closed 2件。#14、#118、#163はIssue。台帳は6,561件の変更ファイルを含む。全件の本文とパスを収集し、以下の主要系統は本文、実装、原票を個別に照合した。 [全件台帳](receipts/pr-catalog/) · [集計](receipts/pr-catalog/summary.json) · [再収集コード](source/work/fda-paid/pr_catalog.py)

回路の親子関係には非圧縮KMBのSHA-256を使う。Gitのhead SHA、回路SHA、ZIPのSHAは別フィールドで照合する。pairedは同一入力と初期測定seedの実測、公式値は対象SHA自身の入力での実測。前世代の成果と反例は [#11の履歴](https://github.com/corcondor/gvqcc/pull/11) と [#651の証拠台帳](https://github.com/corcondor/gvqcc/pull/651) に接続する。

## 900Q DQI

| 元のPR | 再利用できる内容 | 適用範囲と検証 |
| --- | --- | --- |
| [#1–#4](https://github.com/corcondor/gvqcc/pull/1) | 共通制御の因数分解。#2は16区間で384 CCXを追加削減 | 初期の821系回路。現行の同一箇所での実測が必要。 [#2](https://github.com/corcondor/gvqcc/pull/2) · [#4](https://github.com/corcondor/gvqcc/pull/4) |
| [#12](https://github.com/corcondor/gvqcc/pull/12) · [#13](https://github.com/corcondor/gvqcc/pull/13) | 42-CCXの反復核を同一GF(2)座標に写し、積の共通部分空間を検査 | 旧回路で4,053反復。代表ケースの84→83削減は未達。 |
| [#532](https://github.com/corcondor/gvqcc/pull/532) · [#552](https://github.com/corcondor/gvqcc/pull/552) | 条件の異なる測定位相を扱う。#552は古典部分を別ビットへ取り出し、元の分岐のまま再合成 | #532は重み20の反例が残り撤回。元の分岐を無視して見つけた重複も撤回済み。 |
| [#577](https://github.com/corcondor/gvqcc/pull/577) · [#597](https://github.com/corcondor/gvqcc/pull/597) · [#599](https://github.com/corcondor/gvqcc/pull/599) | 既存の複数HMRに対する位相補償を一括し、積の前置計算を共用 | q36cの特定区間。#599では2,048合法入力のNative診断で値・位相・マスク誤り0、結合測定の独自比較で総計642 paid減。現行SHAと公式両saltへの接続は別途検証。 |
| [#648](https://github.com/corcondor/gvqcc/pull/648) | GF(2)の座標変換の逆転置で既存HMRの位相を戻す | 既存のランダム判定を保持した親の結果。完全なゼロ判定の証明には使えない。 |
| [#659](https://github.com/corcondor/gvqcc/pull/659) · [#660](https://github.com/corcondor/gvqcc/pull/660) | 同一の4 CCXを共有する台帳変換 | 4＋4とは数えない。7c819f9fは315,792.04 paidの比較原票がある。479,694,312命令で現行上限を超える。 |
| [#663](https://github.com/corcondor/gvqcc/pull/663) · [#680](https://github.com/corcondor/gvqcc/pull/680) | 二つの12-CCX層を既存HMRの対象変更で融合。#680は正規化前に同じ変換を適用 | #663は別親のNative、#680は別親の独立C++で−24 paid。この24は一度だけ数える。#680の古典ビット削減後も479,507,824命令。公式両salt未実施。 [命令数と古典ビットの原票](https://github.com/corcondor/gvqcc/blob/0613539ae3/research/dqi315792-fusion663-20261210/continuation/receipt.json) |

**#663 のHMR対象移送を900Q全回路6c58e9baへ移植した。** この監査では、非圧縮SHAを照合した900Qの正規化済み復号本体 a7aa01c6 と、融合ZIPの全KMB 091097cf の双方で、同じ物理オペランドを持つ生成・消費の各12ゲート列を検出した。3オペランド列の位置は215,072と216,703。これは構造の入口と出口であり、区間全体のオペコード一致や到達条件の証明は含まない。元のC++と境界チェックで異なっていたCNOTの残し方を修正して再生成した。同一1,024件で315,777.12から315,753.12 paidへ減り、復元・位相誤り0。512件の強制ストレスでは親と全量子出力・位相が一致した。 公式両saltの平均paid・復元/位相誤りは、既定 315,811.22・33/0、notebook 315,816.69・17/0。 同一入力・初期測定seedの失敗再試験で、移送による新規復元誤り49件。正しい失敗レーンは全件で旗が1、XとZが異なり、fY=fZが不成立。採用保留。 [900Qの生成、Lean、Native・公式原票](MEASUREMENT_TRANSFER.md) [照合原票](receipts/pr-catalog/hmr-transfer-anchors.json) · [#680の正規化前後の検証](https://github.com/corcondor/gvqcc/blob/0613539ae3/research/dqi315792-fusion663-20261210/README.md)

測定対象を $u$ から $v$ に移す場合、到達状態で $u=Av+d$ が成り立てば位相指数は $r^{\mathsf T}u=(A^{\mathsf T}r)^{\mathsf T}v+r^{\mathsf T}d$。$A$ が既知で可逆なら一様な測定ビット列を逆向きにも対応させられる。$d$ の補償費用、測定後に参照される古典ビット、同じ分岐での関係式を現行KMBで検査する。 [#663の境界条件と式](https://github.com/corcondor/gvqcc/blob/0d50dda246/research/dqi_hmr_transfer24/RESEARCH_NOTE_JA.md)

### 位相と誤り修復

現行候補の45箇所の測定消去にはSMTとLeanの局所証明がある。10ビット版と17ビット版で公式の誤り率が異なるため、HMRの節約と射影幅の効果はそれぞれ実測で見る。#582・#585には積のゼロ判定を有限体の因子の判定に移す別案があり、出力のアフィン項が因子の平行移動として吸収できる場合に限る。既存の測定位相を含む物理区間の証明が必要。889Q短縮版の #678 は歴史的記録で、現行の実測はmainのAGENTS.mdにある。 [900Qの実測](MAOXIN_METHOD.md) · [#582](https://github.com/corcondor/gvqcc/pull/582) · [#585](https://github.com/corcondor/gvqcc/pull/585) · [889Qの現行記録](https://github.com/corcondor/gvqcc/blob/main/AGENTS.md)

## Chemistry

- #4は前後バンクからの到達入力とHMR位相を、#7は旧4,030-CCX版で単独の積置換0件を記録。#18は複数バンクの出力基底を共用し、C46の別構成で9,607→9,301 CCX。現行3,185-CCX版への削減値としては使えない。 [#4](https://github.com/corcondor/gvqcc/pull/4) · [#7](https://github.com/corcondor/gvqcc/pull/7) · [#18](https://github.com/corcondor/gvqcc/pull/18)
- #20は汎用qrom-planで3,357→4,202 CCX。k8は211→265。元のk8では直前の正しい角度語を初期値にすると1,219アドレスすべて一致する一方、初期値を全ゼロにした独立XOR契約では11,597ビット不一致。固定の低位キャッシュと任意の入力語を扱う生成器をそのまま適用すると別の契約を合成する。 [#20の最終再現原票](https://github.com/corcondor/gvqcc/blob/d7d678635e/experiments/oss_chained_angle/STEP1_20261123_RECEIPT.md)
- #175から#179は3,312→3,267 CCX/passの系統で、4バンクを231 CCXまで削減。#401・#407は別の3,262版で、既存積の辞書を固定した境界輸送の制約と陰性結果を記録。現行融合ZIPは3,185 CCX/pass、k1/5/7/11が各231、k0が240。 [#175](https://github.com/corcondor/gvqcc/pull/175) · [#179](https://github.com/corcondor/gvqcc/pull/179) · [#401](https://github.com/corcondor/gvqcc/pull/401) · [#407](https://github.com/corcondor/gvqcc/pull/407)

**今回の実測。** 現行15本のKMBで、実際の前・次バンクの角度語を入力にした36,570遷移について、全状態と各HMRの位相係数を照合。3,185個すべてのCCXを調べ、既存量子線のXORへの置換と作業線の測定消去はいずれも0件。さらにX・CXだけを挟む連続CCXの全2,829組では、入口線形空間で剰余を取った出口の階数増分がすべて2だった。各CCXは最大1方向しか加えないため、各区間の同じ入出力契約を1個のCCXと線形ゲートだけで実装することはできない。改善探索では、バンクの境界をまたいで中間語を再符号化し、消費側と測定位相も同時に合成する必要がある。 [単独置換の原票](receipts/pr-catalog/chemistry-reachable.json) · [2ゲート区間の階数原票](receipts/pr-catalog/chemistry-pair-rank.json) · [検査コード](source/work/fda-paid/inspect_reachable_chemistry.py)

## InvSqrt

#679は36Q完全回路で局所復元器を63→33 paidに下げた。全体1455.5 paidは実親1432.25 paidを上回り、次の移植候補には採点差を含めて判断する。 [#679の原票](https://github.com/corcondor/gvqcc/pull/679)
