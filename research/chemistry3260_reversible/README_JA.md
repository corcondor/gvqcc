**3260 paid/passは未達です。新しい削減回路はありません。**

この研究はChemistryの全15ローダーを対象にします。比較元は128Q、合計302,078命令、3,262 CCX、CCZなしの完成版です。測定乱数のseedを変えても、完成した1パスあたりの実行paidは3,262でした。DQIの616 paid判定器の接続や68件の復元エラー修復は、この結果には含みません。

比較元は別チャット「3260再合成探索」から2026-12-01 JSTにダウンロードしました。会話の報告だけでなく、全15本のKMBを読み直しました。

- 会話ID: `6b0d9530-b76c-83ec-a139-68638c9e04c3`
- 元ZIP: `GVQCC_Chemistry_3260_DoubleChart_ExactTriads_RESEARCH.zip`
- ZIP SHA-256: `819bc3480b84aa44b3d5301664abc038e4331a576fa524c808a0a5a70410b129`
- NPZ SHA-256: `dcc713f35fcbe66ea80225b81363a8801893a9dbbf1ebf52f89b1b6ebfd06988`
- 各KMBのSHA-256: `source_manifest.json`に記録しています。
- 関連する公開監査: [#401](https://github.com/corcondor/gvqcc/pull/401)、[#402](https://github.com/corcondor/gvqcc/pull/402)、[#407](https://github.com/corcondor/gvqcc/pull/407)、[#408](https://github.com/corcondor/gvqcc/pull/408)。これらのPRの報告は、本研究の新しい削減量には加算していません。

最初に調べたローカル旧版はNPZが同じでも、条件付きCCZが1個残っていました。`results`、`retained_phase_results`、`retained_phase32_results`、`quotient_results`と、それらに対応するログはこの旧版の予備調査です。最新版の改善実績としては扱いません。この不一致を確認した後、上記ZIPの実回路を取得して比較元を固定しました。`pin_inputs.py`は最新版に対する全ての後続実験でNPZと全15本のKMBのハッシュを検査します。

実行した検証と探索は`summary.json`に集計しています。

| 検証・探索 | 実施範囲 | 結果 |
|---|---|---|
| 独立KMB再生 | 1,219アドレス × 往復2方向 × 15本 | 36,570遷移で不一致0 |
| 測定位相係数の厳密検査 | 上記の到達状態、係数×アドレス3,671,628件 | 不一致0 |
| Native KickMix 1.0.0 | 上記全入力、seed 17・391・20261201 | 109,710回のローダー実行で値・位相のエラー0 |
| 三積から二積への探索拡張 | 10バンクの出力方向依存446組、28,094個の第一因子 | 557,061回の厳密な対の検査で候補0 |
| 3組・4組の同時基底交換 | 6実験、試行39,183回、そのうち候補を評価できた13,142回 | 全補間条件を満たす候補0 |
| 計算済み出力線を利用する二段合成 | 10バンク、第一因子33,229件、各バンク20秒上限 | 第一段の候補0。全域探索ではありません |
| 完全二次閉包による必要条件 | Bank 2の3組、各6通りの座標 | 全て条件を満たしました。排除証明にはなっていません |
| Z3による任意因子探索 | 2バンク、各3通りの座標、各40秒 | 6件ともUNKNOWN |
| CryptoMiniSatによる任意因子探索 | 同じ6件、各35秒、反例行を追加 | 6件ともUNKNOWN。192行までの制約で停止 |
| 全行を最初から制約する探索 | Bank 2の1座標、2,438行、60秒 | UNKNOWN |

Native KickMixでは各バンクの全128本の量子線を期待値と比較しました。選択線の保持、角度語の変換、作業線の初期化もこの比較に含まれます。各測定の係数を追う独立再生は、規定された往復入力上で全測定履歴に対する位相相殺を検査します。任意の角度語を入力した場合まで証明したとは主張しません。公式Chemistry評価器や新しいLean証明は今回実行していません。公式スコアの更新、提出、採用版の置換はありません。

新しい探索の接続条件は次のとおりです。行集合を1,219アドレスの往復入力とし、各量子線の値をこの集合上のBoolean関数として扱います。CCXは標的の値を `v XOR (a AND b)` に変えます。三積の出力方向の和が0になる場合、二積への置換は、二つの積の差に対応する関数を新しい積で作れるかという問題になります。`expand_triads.py`は元の「各対の4制御」の制限を外し、三積の6制御全体と、不変な座標全体から第一因子を調べます。第二因子は各第一因子について線形方程式で求めます。成立した式だけを全2,438行で再検査します。

`dirty_triads.py`はさらに、他の積を計算済みの出力線も利用します。始状態と終状態に共通する関数空間を保持し、二つのCCXが途中で利用できる基底を順に変える場合を調べます。`sat_dirty_first.py`と`xor_solver.py`は、第一因子を列挙された候補に限らず任意の線形結合として探索します。制約の一部だけを満たしたモデルや、時間切れのUNKNOWNは採用しません。現在は物理回路に接続できる証人が0件です。

Bank 5では同時3組交換の補間残差の合計が、比較対象の最良記録7から6へ下がりました。しかし三つの必要条件のうち満たしたものは一つだけです。この改善はKMBの変更でもpaid削減でもありません。Bank 7では二つの条件を満たす既存記録を超えませんでした。

再現には、元ZIPをこのディレクトリの `artifacts/peer3260` に展開します。`artifacts`内のKMB・NPZ・別チャット由来の表はGitの対象外です。元ZIPと展開済みの全データはローカルで保持しています。探索中に元KMBやNPZを書き換える処理はありません。次はリポジトリのルートから実行します。

```powershell
python -X utf8 research/chemistry3260_reversible/verify_native.py research/chemistry3260_reversible/artifacts/peer3260/phase_bridge_final research/chemistry3260_reversible/native_baseline_receipt.json
python -X utf8 research/chemistry3260_reversible/expand_triads.py research/chemistry3260_reversible/artifacts/peer3260 research/chemistry3260_reversible/expanded_results --seconds 45 --global-left
python -X utf8 research/chemistry3260_reversible/multichart.py research/chemistry3260_reversible/artifacts/peer3260 research/chemistry3260_reversible/multi_results --bank 7 --arity 3 --seconds 120
python -X utf8 research/chemistry3260_reversible/dirty_triads.py research/chemistry3260_reversible/artifacts/peer3260 research/chemistry3260_reversible/dirty_results --seconds 20
```

探索時間とハードウェアによって試行数は変わります。最良候補が既にある出力先から再開する場合も、試行経路は変わります。CryptoMiniSatの実行には`pycryptosat==5.18.0`が必要です。今回使用したWindows用wheelは`artifacts/wheels`、隔離したインストール先は`artifacts/solver_vendor`にあります。`CHEM3260_XOR_SOLVER=1`でこの解法を選び、`CHEM3260_XOR_ALL_ROWS=1`で全行を最初から追加します。小さな既知の二次式・三次式での陽性/陰性検査も`solver_sanity.json`と`xor_sanity.json`に保存しています。
