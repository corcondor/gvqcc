# 36Q InvSqrt：既存の線に XOR 差分として積を保持する
原回路制作者: **Syed Asad Ali**。帰属は [NOTICE](NOTICE)、ライセンスは [LICENSE.txt](LICENSE.txt)。研究記録のみ。提出・main変更・記録更新なし。

基準は [combined36.kmb](https://github.com/corcondor/gvqcc/blob/f1fa33d23587fe35d98951581bd8597d27e4c741/research/invsqrt36-hyperplane-carry-20261212/combined36.kmb)、SHA-256 `8c437657f3ddb48704bf250b04b6117c04e3d7820bfb387de9c9177b83dfa5df`。36Q、33一般角、期待1429.8125 paid、公式費用60,013.04917/60,012.99100。以下は宣言を除いた0始まりの命令位置。

## 成立した部分
- 命令15620で作る積 P を15629で測定せず、旧 q14 がゼロのとき q7 と q14 を SWAP。以降 q14 を専用の保管線にせず、その上で元の算術も行う。15764直前の差は **q14 → q14 XOR P だけ**。その間の追加 Z 符号2回は同じ b291 で相殺し、位相差はゼロ。[全3,133,452入力・全測定履歴の記号検証](shadow_proof.json)。
- 壁は15764の `CCX q14 q15 q30`。差分は P AND q15 で能動入力362,116件。変更後の35本（標的q30を除く）の0〜2次の単項式を並べた行列には、元の積 q14 AND q15 が入らない。8,192入力から262入力の双対証拠を抽出。列の階数609、拡大階数610。**この保持配置・時刻で元の標的更新を1積で再現**する案だけを除外する。出力の定義や測定順まで変える合成全体は除外しない。[証拠と入力列](dual.json)。
- このずれを後段へそのまま流すと、16046ではデータ差は q9 のみに集まるが、P 全体ではない。b1403で本当に必要な述語の91,894入力中、24,263しか残らず、67,631入力で欠落。位相差も3つの測定枝に残る。[記号伝播](lookahead.json)・[必要な支持との比較](assess_tail.json)。次は「元の15764出力をその場で作る」のではなく、15764〜15854をまとめて変え、測定後に生きるデータと符号だけを一致させる。

## 実回路の比較用候補（採用外）
15727〜15734を直接測定＋位相補償へ置換。窓内で q9 を直接参照しないが他の区間は未変更、P の持ち越しも未統合。全入力・全測定履歴で窓のデータと符号が一致。公開Verifierのdefault全入力各1ショットもPASS、期待paidは1429.8125→1430.3125、実測費用60,030.88673。追加CCZが0.5 paidかかるため競技版に採用しない。[生成](q9_virtual.py)・[原票](q9_virtual_verify.json)。

## 同じ探索を繰り返さないための記録
8,192入力のパネルで検査したモデルのみ。退役線と後段CCXの組2,552、同位置のCCX後出力のアフィン化1,621、HMRの前倒しと無料補償293、測定枝で量子作用がゼロになる有料ゲート1,712の各探索で採用候補なし。既存33角の最小余裕LPも改善見込みは費用0.000004未満。丸め・有界LPモデルの診断であり、公式採用の根拠ではない。JSONと探索コードを同梱。

## 再現
固定リンクから基準をダウンロードし `combined36.kmb` として保存。Python 3.12、NumPy、SciPy（margin.pyのみ）と公開Verifierと同じKickMixを使う。
```sh
sha256sum -c PARENT.sha256
python q9_virtual.py
python certify_virtual.py
python certify_shadow.py
python dual.py
python lookahead.py
python assess_tail.py
python verify_submission_invsqrt.py q9_virtual36.kmb --shots-per-x 1 --batch-size 2044 --max-workers 5
```
