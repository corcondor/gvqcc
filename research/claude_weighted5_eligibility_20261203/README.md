# Weighted5 パッケージの公式検証と提出可否(2026-12-03)

何も提出していません。回路ファイルはここに含めません。

## 結論

- **Weighted5 DQI(`5f2aadc0…`、900Q、451,625,968 op)は、現状のままでは提出できません。**
  1. 本番の採点コード `metric/google-quantum-ai-metric`(2026-10-22 版が最新)の `read_circuit` は、
     量子ビット・古典ビットの番号が `2**30 // 1536 = 699,050` 以上の回路を拒否します。
     Weighted5 の古典ビット数は **978,242**(実ファイルのヘッダで確認)なので、検証の前に不合格になります。
  2. 公式の DQI 検証器(空の salt と `notebook-verification`)は、Kaggle の CPU 環境でどちらも
     強制終了しました(終了コード −9、最大常駐メモリ 29.9 GB)。後で終わった全体検証でも、新規の 2 salt を含む
     4 回すべてが同じように止まりました(`results/weighted5_full_official.log`)。化学と InvSqrt は PASS です。
- 元の親回路 `a3b24cb4…` も古典ビットが 707,918 で上限を超えています。この系統を提出するには、
  ビット番号を詰めて 8,868 以上減らす必要があります(番号の付け替えは回路の意味を変えません)。
- 同梱の記録は分割実行(slice)の結果で、公式の 102,400 ショット評価はしていないと書かれています。

## 化学(直交ゲージで回し直した `submission.npz`、`db0c56ca…`)

公式の化学検証器で、3 salt(空、`notebook-verification`、新規)とも **PASS**。

- score 244,316,091.3137(公開 3,225 版 244,316,574.1444 より 482.8 小さい)
- λ_eff 46.8652585598、Toffoli 12,872、405 qubit、error_1 / error_2 = 19.99999996 mHa
  (しきい値 20 mHa の直下なのは公開版と同じ)

## 静的監査(`AUDIT.md`)

包み部分(回転・候補の分離・書き換え・KMB の継ぎ合わせ)の論理に欠陥は見つかりませんでした。
実ファイル全体の検査と、デコーダ自体の誤り率の測定はしていません。誤り率を測る追加の実験は、
上の理由で提出できないと分かったため途中で止めました。

## 代わりの提出候補

本番の採点器は、各ベンチマークの乱数の種を「その回路の SHA-256 ＋ 非公開の split salt」から作ります
(`verify_submission_dqi.py` の `_initial_seed` と採点コードの説明)。同じ DQI ファイルは公開側で
同じ試験を受けます。私たちの q36c の計算値 33.47371 は、公開点 33.47371 と一致しました。

### 案 C: 現行 q36c の DQI ＋公開 InvSqrt ＋新しい化学(`results/option_C.log`)

- DQI `3fb3bafb…`(q36c の提出物と同じ回路)、InvSqrt `19ac00a3…`、goodpjw2008 の ANGLE 回路＋新しい `npz`
- zip SHA-256 `48af04a6e74463a4bfc27b53809d5a20de26733fda6257e95fc4e85caafd6079`(非公開カーネルの出力、v1)
- 公開点の予測 **33.6225**(現行 33.47371)
- 本日の公式検証: 化学 PASS、InvSqrt PASS(60,127.786)、DQI PASS(空の salt で値の誤り 1、新規 salt で 0)
- DQI は q36c と同じ回路なので、公開・非公開どちらの split でも DQI の結果は q36c と同じになる。
  q36c と比べて InvSqrt と化学のコストだけが下がる。

### 案 A: 公開束の DQI ＋公開 InvSqrt ＋新しい化学(`results/option_A.log`)

- DQI `4b572141…` と InvSqrt `19ac00a3…` は公開束(公開点 33.62172)と同一、化学は新しい `npz`
- zip SHA-256 `09308fe9b966e6ead3cf9d1828714e14ced9f94cf21a74d7c59002055880c0b5`(非公開カーネルの出力、v2)
- 公開点の予測 33.6218
- 公式 DQI: 空の salt で誤り 0(33.6218)、`notebook-verification` で 1(33.5705)、新規 salt で 3(33.4881)。
  3 回で 4 件なので、非公開側で誤りが出る可能性が高い。**勧めない。**

どちらも「試したすべての salt で DQI の誤り 0」は満たしていません。公開回路の組み合わせなので、
賞の対象外です。

## 由来

Original builder: **Syed Asad Ali**(Apache-2.0)。ほか maoxin123、Elias T.-H. Shieh/team、konrad、
Tony Li、Team ThemBones、Atakan Aldemir、goodpjw2008、alex chilton、Aaron Flouro、Rithvik Redrouthu、
varianceofx、evgendvorkin ほか公開物の作者。
