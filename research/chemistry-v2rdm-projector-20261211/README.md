# 37点研究: DFTHCSOSの固定シフト制約とPSD因子再構成

**研究用・不採用。元の15本の実KMBに新しいNPZを接続して検証した。合格した削減版はない。新しいKMBバイナリの生成、採用、マージ、競技提出なし。** 33.71を構成する化学部門の既知KMB・係数だけを対象とし、総合アーカイブやKaggleスコアを再計測したものではない。

## 出典と対象

- [Kaggle公式の評価](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/overview/evaluation)。
- [公式スコア説明・固定シフトと受理条件](https://github.com/Inzainos/quantum-circuit-compilation/blob/4277c767440df9efb8a90860ae2ce47028e46ba9/verifiers/dfthcsos/SCORING_README.md#L8-L14) (Kaggle実行環境との[ハッシュ照合記録](https://github.com/corcondor/gvqcc/blob/e8c0efccc5161a2bd80edd72807e845f06bdb637/chemistry_current_contract_provenance.md))。指定DFTHCSOS形式、固定シフト、厳密な E_gap > 3.914898、Lambda > 49、二つの20 mHa条件。外部のSOS下界証明そのものは競技に入力できない。角度KMBの128Q上限と部門全体の評価Qは別。
- Rubin、Low、DePrinceの[原論文§II・IV](https://arxiv.org/html/2602.05069v2) は重み付きSOSとv2RDM双対を説明するが、一般のPSD演算子因子・対称性シフトをこの競技の入出力が受理するとはいっていない。ここでは別の対称性シフトを挿入せず、実装可能な固定シフトのPSD因子だけを変更した。
- 既存の[PR #153](https://github.com/corcondor/gvqcc/pull/153) にはスケール連続化・1体モーメント保存と直交ゲージ試行がある。この記録は別の実体 R=9, B=127, C=45 に対する列ごとのPSD変形、双対上限、C44への実接続検証。公開勉強例には[Kaggleの固定ローダー再フィット](https://www.kaggle.com/code/areebbb/qai-same-gates-better-chemistry-31-69052)があるため、固定ゲートの係数変更という枠組み自体を新規とは主張しない。

親のNPZ SHA-256: b11431443065a3a608113e94442a731925f050961093f4385183a678243c97b0。
公式 chemistry digest: ab77197fd5013b66cd2f599f9a71179fc00e8f5f940faff324dba95735dd508a。
公式配布由来の未変更CPython 3.12版verifierを用い、既定・notebook-verification の両方について78,016ショットを実行しPASS。両方 score 242,778,329.13144565、T=12792、Q=405、片道ANGLE T=3185。Lambda=282.42488318975654、lambda_eff=46.86152787070732、E_gap=3.914898000050016。固定Lambdaで E_gap を不許可の等号まで下げても、λ_eff の相対削減率の上限は約6.34×10⁻¹⁰%。15%のgap削減は不可。T、Q、E_gap固定で部門費用3%削減には、Lambdaを265.84925783以下（−16.57562536）にする必要がある。

## 新規の検証

|候補|変更|結果|
|---|---|---|
|C44 sparse|各ブロックでオフセットに直交する二列方向を除く|公式既定 FAIL: error_2=45.5068 mHa|
|C44 dense|同じ制約でE2を最小化する密な除去方向を選ぶ|公式既定 FAIL: error_2=21.3515 mHa|
|C44 dense + rescaling|残存列のPSD重みを再配分|公式既定 FAIL: error_2=21.3398 mHa|
|C45 fixed-gap scales|正の列スケールを最適化|改善なし。変動 1e-10 超の列0、候補の公式検証なし|

C44候補は15本の元のKMBを一切変更せず、新規NPZのC軸だけを縮約し、同じハッシュのKMBで公式verifierを実行した。一体交差モーメント変化の最大絶対値は9e-16未満、オフセット二乗ノルムの記録上の差は0。denseのLambda_2は268.51403104から277.98378441に増えた。誤差を壊さない圧縮やスコア向上は未達。3%の費用減を目標にするなら、Lambda固定では総Q≤392（現在405）か、総T≤12408（現在12792、片道ローダー≤2993）が単独で必要。

## 同じGramを使う限りゲージで減らない

A_r=[w_r; H2_I_r] とする。公式の物理オフセットは z_r=H2_I_r−sum_b w_r。各ブロックで
\[
\Lambda_{2,r}
=\frac14\sum_c\left(\sum_b |A_{r,bc}|\right)^2
\ge \frac14\sum_{i,j}|(A_r A_r^\top)_{ij}|.
\]
これは成分ごとの三角不等式。実候補には全9ブロックでこの下界が二重精度の丸め範囲で鋭い（両方の合計268.5140310424713）。同じ拡大Gramを保つ直交ゲージや任意の因子化では改善余地が認められない。この主張を、異なる角度や任意の近似Gramまで一般化しない。

固定角度を復号した全1143射影ベクトルの計算上の階数は1143、Gram最小固有値1.2572668061e-4、各wの階数45。したがって同じ射影辞書で**厳密に同じ**2体テンソルを保つ場合、辞書に左逆が存在するという条件の下で各wのGramが固定され、C44化はできない。数値階数は形式証明ではなく、許容誤差内でのC44全体の否定でもない。

## 列スケール全体の双対下界

正の s_i で w_i' = sqrt(s_i) w_i 、z_i' = z_i / sqrt(s_i) とする。交差モーメント w_i' z_i' は厳密に不変。sum(z_i²/s_i)=sum(z_i²) を課すと、固定した1体演算子・そのスペクトル・E_gapも不変。二体誤差二乗は t=s−1 に対して e0+2mᵀt+tᵀQt、Q_ij=(X_iᵀX_j)²。Lambda_2は s>0 上で凸。cをLambda_2の s=1 での劣勾配とおく。任意の μ>0、ν≥0 に対し、r=c+2μm−νz² とおけば、凸関数の支持接平面と二次形式の平方完成から、
\[
\Lambda_2(s)\ge \Lambda_2(1)+\mu(e_0-0.020^2)-r^\top Q^{-1}r/(4\mu).
\]
Q の正定値はこの実データで数値確認 (最小固有値 7.0746e-5)。上式の双対候補の数値評価は下界268.5140252882449、最大の差は約5.7543e-6。すなわち同じスケール族を全域で動かしても、固定のT/Qで化学費用の削減余地は数値評価で約2.491（相対約1.026e-6%）。式の証明と入力・丸めを含めた浮動小数点の数値評価は区別する。区間演算・Leanによる実データへの厳密接続はしていない。一般のPSD再学習、異なる整数角度、異なるシフトを許した課題の下界ではない。

## 再現

stock の15本のKMBとNPZ、公式FeMoCo固定シフト/FCIDUMP、公式verifierとKickMix 3.12を準備し、PYTHONPATHを設定。親NPZの角度語で内部解析し、最終判定は公式がKMBから独立に復号した実出力による。

    python -B -m dfthcsos.verify STOCK
    python -B -m dfthcsos.verify STOCK --salt notebook-verification
    python -B rankdrop.py STOCK OUT
    python -B -m dfthcsos.verify OUT/axis_offset
    python -B -m dfthcsos.verify OUT/dense
    python -B reallocate.py OUT/dense OUT/refit
    python -B -m dfthcsos.verify OUT/refit
    python -B scale.py STOCK OUT/scaled
    python -B scale_dual.py STOCK OUT/scaled

親の15本のKMBのSHA-256、生成NPZのSHA-256、公式判定は receipts.json と receipts_completion.json。使用資材ハッシュ: verify.py 0775be7a528922367caebe9e4d051d6199811f1aefeaa4b793eaaa4621b8ec9d、scoreinfra/circuits.py fc027b52fdcebe14404f403a089122485d097ed65d03e6d989623d620b1ab68c、scoreinfra/dfthc_math.py ae82898d47a7a86b96378fb906e0f8a9f46003065cf19c7c09952a123b5b5af8、fixed_shifts.npz 7b7facf63fe35a9d9d3d00787ffdb700c863fa845fe4724d7f7c54778151cd87。
