# 900Qの未知ロケータ、位相重み、規格化の作業線

## PR #682を移植するための照合

#682は、中間値を消した量子線を別の処理で再使用し、既存の内部インターフェースで12Qを削減した。通常プロファイルは298,473 paid。固定次数で生成した位相段は286,125、115,605、72,357 paid。供給済みのロケータと保持35症候を受け取る。独立の広い256件では不一致66件、固定128件では0件だった。生の70症候からの動的な次数選択は今後の統合作業として記録されている。 [PR #682の実装と原票](https://github.com/corcondor/gvqcc/blob/157a6702da61297ff446a5f8924862e1c719605e/research/dqi-unified-integration-20261211/INTEGRATION_JA.md)

`450f1500` の実KMBをSHA照合し、振幅規格化の入口に再使用できる0状態の量子線を60本特定した。命令を追跡して個々の線を確認した。左入力336ビットは420ビットのロケータの部分空間で、各ブロックは48ビットの剰余 $D\bmod q_i^2$ を受け取る。右入力336ビットはロケータとは独立な同時入力である。7ブロックで全420ビットの基底を比較し、7本の異なる二次式を復元した。位相走査の入口で直接空いている線は10本だった。 [作業線と入力の追跡](receipts/coherent-locator-weight/normalization-block-inputs.json) · [全基底のCRT検証](receipts/coherent-locator-weight/normalization-crt.json) · [位相走査の測定](receipts/coherent-locator-weight/phase-weight-wires.json)

## 同じ入力・測定seedでの全回路

900Qの全KMB `222679b5` は、各評価点の量子ロケータから根の指示値を作り、その値を公開マスクと振幅に掛けて位相を付与する。1,024件で全量子線、公開マスク、位相が親回路と一致した。命令数は251,945,106。平均paidは **315,757.26367 → 317,766.06250（+2,008.80）**。 [同一条件のNative原票](receipts/coherent-locator-weight/paired.json)

| 実行命令の平均 | 親 | 候補 | 差 |
| --- | ---: | ---: | ---: |
| CCX | 309,050.47656 | 313,067.14160 | +4,016.66504 |
| CCZ | 6,598.78711 | 4,590.92090 | -2,007.86621 |
| CSWAP | 108.00000 | 108.00000 | +0.00000 |

分解した根重みを明示的に作る方式は、4,025個の通常セルで実行時にCCXを1回増やし、元のCCZを除く。早く消した部分積の測定位相を戻すため、2分の1の確率でCCZを実行する。各セルではHMRとリセットの合計、元から見えていた測定コインの位置を維持する。 [生成器](source/work/wronskian_phase/locator_sweep_weights.py)

## 公式両saltの全回路

各SHA自身から入力と測定seedを再生成し、各saltで102,400件を実行した。

| KMB | salt | 平均paid | 復元誤り | 位相誤り | 判定 |
| --- | --- | ---: | ---: | ---: | --- |
| `450f1500` | 既定 | 315,817.66835 | 0 | 1 | PASS |
| `450f1500` | notebook-verification | 315,815.65223 | 0 | 1 | PASS |
| `222679b5` | 既定 | 317,826.03503 | 1 | 0 | PASS |
| `222679b5` | notebook-verification | 317,830.22514 | 0 | 0 | PASS |

候補の復元誤り1件は同じ入力と測定seedの親でも再現した。親の公式検証で出た位相誤り2件も候補で再現した。両saltの位相誤り0件は候補自身の入力集合での測定値。全回路のpaid削減と35係数×34係数の一括置換は未達。 [候補の公式原票](receipts/coherent-locator-weight/official.json) · [候補側反例の照合](receipts/coherent-locator-weight/official-error-pairs.json) · [親側反例の照合](receipts/coherent-locator-weight/parent-official-error-pairs.json)

## 位相と多項式の接続

各点 $a$ で $g_a=[D(a)=0]$ とし、もとの位相ビットを $g_a(u_a\oplus\bigoplus_j m_{aj}k_{aj})$ と書く。 $k_{aj}$ は回路内の振幅評価、$m_{aj}$ は公開ビットである。$g_a$ と各 $k_{aj}$ のCZを公開ビットで選び、 $g_au_a$ のCZと合成した。これにより公開マスクを制御線にまとめるCNOTを位相の周囲から除いた。 [Lean局所証明](source/work/wronskian_phase/CoherentLocatorWeight.lean) · [Lean出力](receipts/coherent-locator-weight/lean.log)

復元したCRTの左側は $D\bmod q_i^2$ まで確定した。右側を35係数×34係数の積の共通係数に変換し、既存の規格化と逆計算の両方に同じ積を使う物理接続が残る。多項式用の出力バンクを別に置くと900Qを超える。有限体上の高次数点と重複評価は Ballet らの §5.2、補助線を増やさない加算型の可逆カラツバは van Hoof の §4.3 を参照。 [Ballet ら、2021](https://doi.org/10.1070/RM9928) · [van Hoof、2019](https://arxiv.org/html/1910.02849v2#S4.SS3)

位相振幅の係数を逆順にした $K_{\mathrm{rev}}$ について、三角せん断の候補は $K_{\mathrm{rev}}=(T^{35}D(1/T))Z\pmod{T^{35}}$ となる。$D$ がモニックなので定数項は1で、積に必要な可変係数は34個である。実回路の規格化の直前から、この式で定義した $Z$ を固定の線形変換で取り出せるかをNativeで照合した。独立375件でロケータの不一致は0件、$Z$ の不一致は375件。同じ物理状態のXOR関係を保てない反例も記録した。 [Nativeの物理境界照合](receipts/coherent-locator-weight/normalization-probe-summary.json)

## 再現

親 `450f1500218049101c46a842715ce7131f2b0439083adb68e9922dc3b6499dce` と [差分ZIP](deltas/GVQCC_900Q_222679b5_coherent_locator_weight_delta.zip) を使う。ZIP内の `apply_delta.py` が親のSHAを照合して完全KMB `222679b569655b852655b1d4cde9fc5eca2df43d0454dbc05e1e24bb9acd1884` を復元する。

生成器の再実行には `source/` と親の生成に使ったNative実行環境を使用する。`locator_sweep_weights.py` の `--emit --official` で全KMB生成と公式両salt、`--emit --audit` で既存の公式反例を同じ入力と測定seedで両回路に再生する。`normalization_block_inputs.py --parent` と `normalization_crt.py` でCRT入力の基底を検査できる。
