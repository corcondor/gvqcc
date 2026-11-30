# 化学課題のToffoli削減探索 — 2026-12-01

**削減は未達です。採用可能な新しい回路はありません。**

比較元はPR #181と全16ファイルのハッシュが一致するV112です。角度ローダー全15本は128Q、299,691命令、3,262 CCXと測定結果で条件付けたCCZ 1個です。期待paidは全15本を一度ずつ実行するpass当たり3,262.5です。測定乱数による採点値の変動を削減に数えていません。元回路、main、採用版、提出物は変更していません。

## 実行した探索

| 探索 | 対象 | 採用可能な削減 |
|---|---|---:|
| 単一積のアフィン置換・HMR置換 | 全15回路、3,262 CCX、条件付きCCZ 1個 | 0 |
| 削除したCCXの全後続作用の伝播 | 全15回路、3,262 CCX | 0 |
| 後段で得る純粋なアドレス座標による再接続 | 全15回路、3,262 CCX | 0 |
| 末尾の線形変換とHMR消去の再合成 | Bank 0、82作業線、指定順序とアドレス2ビット積55種類の保持条件 | 0 |

探索は1219合法アドレスの順方向・逆方向の計2438状態を各バンクで扱います。元回路の出力・作業線に加え、各HMR乱数の位相係数も検査しました。全体では36,570状態遷移、3,671,628個の位相係数とアドレスの組を扱います。この有限の入力集合や限定した置換形式の否定結果を、一般の回路最小性証明とは呼びません。

末尾の再合成では、出力を取り出す可逆な線形変換を作り、消去対象を残存線上の二次式で表す証明書からZ/CZ補正を生成しました。指定した順序では82本のうち81本まで消去できましたが、残り1本にpaidが必要となりました。保持する座標の変更と、残存次元12以下での超平面探索でも、この固定した末尾からpaid削減は得られていません。幅や最適性の一般的な下界ではありません。

## 実KMBで棄却した候補

V112の唯一の条件付きCCZを単純に削除した全15本のKMBを生成しました。角度データの出力は変わりませんが、128アドレスの順逆両方向、計256状態でHMR位相係数が非零です。最初の順方向反例はアドレス515です。

変更していない公式検証器とNative KickMix 1.0.0を、既定の64 shots/address設定で実行しました。結果は `ANGLE_0: uncorrected phase (measurement kickback)` でFAILです。FAILしたためfresh saltの再実行やエネルギー合格の主張はしていません。既存V112の78,016ショットPASS原票は来歴資料として同梱していますが、今回の新規PASSとして数えていません。

この棄却は**V112からCCZだけを削った候補**に限ります。PR #401以降で記載された別の3,262.0版を棄却したものではありません。

## 既存研究との関係と不足物

- [PR #181](https://github.com/corcondor/gvqcc/pull/181): ハッシュで確認した比較元V112です。
- [PR #401](https://github.com/corcondor/gvqcc/pull/401): 3,262.0 paid/pass、302,078命令、CCZゼロの別の実回路が記録されています。バイナリ・生成ソースは別配布とされ、この作業では未取得です。公式検証も未評価です。
- [PR #403](https://github.com/corcondor/gvqcc/pull/403)、[PR #404](https://github.com/corcondor/gvqcc/pull/404)、[PR #406](https://github.com/corcondor/gvqcc/pull/406)、[PR #407](https://github.com/corcondor/gvqcc/pull/407): 固定辞書、位相輸送、角度の符号自由度などの探索と否定結果を確認しました。これらを新規削減として加算していません。

新規Lean証明、3,262.0未満の回路、公式PASS、スコア改善はありません。成功した部分だけを完成回路の削減として報告していません。

## 再現

Python 3.12、Native KickMix 1.0.0を使用しました。比較元の絶対パスとSHA-256は `receipts/audit_manifest.json` にあります。以下はリポジトリのルートから実行します。`SOURCE` はハッシュが一致するV112全15 KMBとNPZを含むディレクトリです。

```text
python research/chemistry_toffoli20261130/reachable.py SOURCE OUT_REACHABLE
python research/chemistry_toffoli20261130/delete_repair.py SOURCE OUT_DELETE
python research/chemistry_toffoli20261130/causal_reconnect.py SOURCE OUT_RECONNECT
python research/chemistry_toffoli20261130/tail_rebuild.py SOURCE OUT_TAIL
```

生成ソースと原票を保存しています。削減なしの同一KMBコピーや、FAILした候補を採用用の新回路として配布しません。
