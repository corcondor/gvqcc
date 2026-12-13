# Apex V5から受理済みGVQCCへの移植

受理済み提出 #59633099 と同一のChemistryとDQIを `submission_3185_verified.zip` から回収した。ZIPのSHA-256は `fb9fd8ceb6c93a65b3f64cfbee3f57478ba0b5b93763b3352f5177f882b7a111`。Chemistry 16ファイルとDQIは[提出原票](https://github.com/corcondor/gvqcc/blob/0edb7655b91a95faff26baaba50e55b43d0a12e4/research/score37-circuit-experiments-20261212/followup/accepted-baseline.json)と一致する。比較の総合スコアには36Q InvSqrtを更新した #59769108 の33.77725を使った。

## Chemistry

[再現コードと検証結果](chemistry/README.md)。[Apex V5の探索](https://www.kaggle.com/code/kalidenaiarys/vqcc-33-63239-lb-apex-dqi-chemistry-refit?scriptVersionId=381783078)から固定角度・軌道割当ての制約を採り、係数と恒等オフセットを現在の親で共同更新した。

| Chemistry | 親 | 移植後 |
|---|---:|---:|
| 費用 | 242,778,329.13144565 | 242,778,329.12511757 |
| Toffoli | 12,792 | 12,792 |
| 幅 | 405Q | 405Q |

公式の既定saltと`notebook-verification`で各78,016ショットPASS。差は **−0.00632808費用**で、他部門を固定した予測スコア差は約 **+2.93×10⁻¹⁰**。5桁の表示スコアは同じで、残差とギャップの境界余裕は小さい。

ANGLEの`k2`はApexのKMBから[元のバンクを再生成](recover_angle2.py)できる。受理版とApex版の差は`CCX q47 q5 q13`の前後にある38対のCX。これを除くと受理版のSHA-256に完全一致し、205 paidのまま37,601から37,525命令になる。これは採点費用の改善には含めない。

## DQI

受理済みの900Q `1a854030307cec0b0df744ad4be285ca61dac6a7fb8ad0bdea4a8466d4f760c5` を調査。対応するゼロ位相判定の開始命令番号は144701113、146008426、151847411（0始まり）。3区間とも24条件と6本の初期クリーン線を持つ。Apex V5の21条件への短縮には真の位相差が生じる。

先に測定できる `q163` が見つかったのは公開親V82の23条件の区間。受理版では `q163` も位相に寄与する。[#600](https://github.com/corcondor/gvqcc/pull/600) は過去の別ハッシュで23条件の早期測定を記録している。この既存成果は今回の採点費用差に含めない。

[#597](https://github.com/corcondor/gvqcc/pull/597) の共同返済探索を24条件・クリーン線6本で再実行した。200,472状態と9,776,955遷移の範囲で最小は29.5 paidで、受理版の区間と同じ。第4区間は7本で29 paidに達しており、後続へ部分積を渡す。対応4区間の測定前倒し候補と、古典ビットだけで値が決まる追加の線は0本。[区間原票](dqi/exact_screen.json)

159,390,997命令を走査し、同じ制御を持つ近傍CCXの104,715組も比較した。交換の証明を通った組は0。全900本に非零の証人がある位置は、既定saltの64合法入力と独立なHMR履歴で3,251,051箇所だった。900→899の単純な再配線が成立しなかった理由と再現コードは別紙に記録した。[ピーク幅の検査](dqi/README.md) · [近傍CCXの原票](dqi/peephole_receipt.json)

受理版の再検証は既定saltで102,400件すべて誤り0、平均315,856.04814 paidだった。別のnotebook saltは28,672件の先頭区間で復元誤りを1件確認し、同じ入力をKickMix 1.0.0でも再現した。[既定saltの原票](dqi/accepted_default.json) · [notebookの先頭区間](dqi/accepted_notebook_prefix.json)

比較用のV82厳密版は自回路SHAから各102,400ショットを実行し、既定saltで復元誤り1件、notebookで0件だった。受理版に接続する候補から外した。[V82の原票](dqi/v82_comparator.json)

## 全18ファイルの組み立て

[係数差分を再現](chemistry/README.md)した後、`GVQCC_InvSqrt_hybrid_20261213.zip` の `parent.kmb` と、固定した3185 ZIPを使う。

```sh
python pack_current.py submission_3185_verified.zip parent.kmb candidate/submission.npz submission.zip
```

今回作成した全18ファイルの出力を非圧縮SHA-256で照合した。[ZIPの原票](package-receipt.json)

このブランチで記録したスコア差は公式費用からの計算値。Kaggle提出とmainへのマージは行っていない。
