# Toeplitzを復号と測定位相へ広げる検査

**末尾の零判定に限らず、量子状態の係数を持つToeplitz演算と、その転置による位相返済を900Qで実装しました。全復号器への接続は未完了です。** [今回の実装, 2026/11, toeplitz_pipeline.py]

今回は、各語がGF(4096)の元である17語の下三角Toeplitz演算を扱います。係数a、右辺b、出力先yは量子レジスタです。実装する値の更新は `y ^= T(a)b` です。aとbは保持します。aの先頭係数が零でも使えるため、行列の逆や非零ピボットを仮定しません。[今回の実装, 2026/11, toeplitz_pipeline.py]

| 同じ値更新を行う方法 | 1回の値更新の静的paid | 量子幅 | 位相・値の契約 |
|---|---:|---:|---|
| 153個の有限体積による直接計算 | 6426 | 900Q | a、b、初期yを保持し、yだけへ積を加算 |
| 33点の補間による計算 | 1386 | 900Q | 同じ契約 |

有限体の乗算には、#351の親が保持する42-CCXの正確な回路を使いました。CNOTとToffoliの実リストから42個の双線形項を抽出し、独立した多項式乗算と144個の基底係数を照合しています。補間についても17³=4913個のテンソル係数を厳密照合しました。単なる無作為入力での近似ではありません。[今回の証明検査, 2026/11, toeplitz_pipeline.py・toeplitz_pipeline_receipt.json]

積が古典マスクmによる位相観測にだけ使われる場合は、転置した係数から位相を直接与えられます。この部品ではpaidが0になりました。これは、後続の量子演算が積の値を読む区間には適用できません。係数aと右辺bも、位相返済が終わるまで保持する必要があります。[今回の実装, 2026/11, toeplitz_pipeline.py]

実測では、同じ512入力を3種類の測定乱数種で検査しました。先頭係数を零にした128入力、非零の初期y、任意の未使用量子線、任意の古典マスクも含めています。直接計算・補間計算・位相だけの計算のそれぞれで、値の更新、逆向き復帰、測定位相、39本の作業線、古典マスクと私有古典線を確認しました。全9実行で不一致は0です。これは512個の同じ入力を9回使う部品比較であり、完成復号器の比較ではありません。[今回の実測, 2026/11, toeplitz_pipeline_receipt.json・logs/toeplitz-pipeline.log]

## 全部を行列として扱う際に残る条件

畳み込み・漸化式・転置された位相観測を、一つのToeplitzの入出力契約で表す方向は有効です。ただし、係数が入力に依存する場合、その係数を求める演算も量子回路に含まれます。また、情報を消した後に行列を掛けても、消した情報は戻りません。[今回のモデルと条件付き障害, 2026/11, ToeplitzInterfaces.lean・Interfaces.lean]

例えばGF(2)上のToeplitz行列 `[[0,0],[1,0]]` は、異なる二つの入力 `(0,0)` と `(0,1)` を同じ `(0,0)` に写します。これは「Toeplitzだから逆向きに必ず戻れる」という推論への反例です。今回の値更新が特異行列でも可逆なのは、a、bを消さず、別のyへ加算しているためです。[今回の定理, 2026/11, ToeplitzInterfaces.singular_toeplitz_collision・singular_toeplitz_not_injective]

密入力68件については、実際に情報を保持すべき境界を特定し、係数・右辺・測定位相をそこから接続する必要があります。今回の6426→1386や位相部品0-paidを、そのまま完成回路のpaidから差し引いていません。[今回の適用条件, 2026/11, toeplitz_pipeline.py・full_comparison_status.json]

## 原典と再現

[乗算原典, 2026/11] corcondor/gvqcc, PR #351 head `c54ba3090300c695aded879e9429e5acd21f1c86`, `research/dqi_frobenius_packed_return/rank42.py`。[元ソース](https://github.com/corcondor/gvqcc/blob/c54ba3090300c695aded879e9429e5acd21f1c86/research/dqi_frobenius_packed_return/rank42.py)。

[今回の実装・実測・定理, 2026/11] [toeplitz_pipeline.py](toeplitz_pipeline.py)、[verify_toeplitz_pipeline.py](verify_toeplitz_pipeline.py)、[実行原票](toeplitz_pipeline_receipt.json)、[ToeplitzInterfaces.lean](ToeplitzInterfaces.lean)。新しいLeanの検査はMathlib 4.35.0を用いるCIに追加しました。
