# GVQCC 37点：表現を変える5方式の比較

これは33.71系を基準とした別研究です。889Q短縮版の修復を本研究で置き換えません。Kaggle提出、採用、mainへのマージは行いません。

## 比較基準

元の18ファイルのアーカイブ原票：default 33.71001455934686 / notebook-verification 33.709979934597754（過去のローカル公式評価。公開LB、新規測定ではない）。

| 課題 | 既存の比較値 (default) | 識別子 |
|---|---:|---|
| DQI | 900Q、315833.1099707実行paid、102400ショットで値・位相の観測誤りは0、ε+ 0.0008660587301657926 | 091097cf… |
| InvSqrt | 36Q、公式C=1669.2156396、費用60091.7630252 | b0be5e29… |
| Chemistry | Λ=282.42488319、E_gap=3.914898000050016、λ_eff=46.86152787、T=12792、Q=405、費用242778329.13144565 | ab77197f…（15 KMB + NPZ） |

[主催者の評価式と提出形式](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/)・[主催者の採点コード](https://www.kaggle.com/code/metric/google-quantum-ai-metric)・[ルール](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/rules)。DQIは R(ε+)×Q²×T。観測誤りゼロとR=1は別。InvSqrtのCには非Clifford回転の合成費用も入る。ChemistryのT/QはANGLEローダーだけではなく、ブロック符号化全体の値。

## 実装の着手前に照合した先行研究

- [ThemBonesの公開Kaggleノート v4](https://www.kaggle.com/code/danishlynxthembones/gift-from-thembones-vqcc-31-67924) §8。InvSqrtは39Q・33回転、正規化、短い平方根、補正除算、主除算の桁再生成。DQIは係数空間由来の射影・CRTと逆元の使い回し。Chemistryは共有ANDやアドレスパリティで角度を実装。公開ノートの表示値を新しい検証原票には転用しない。
- DQI: [Tang–Han](https://arxiv.org/abs/2207.11079) の古典速度比は別のRS符号（512冗長点）。70点の量子費用ではない。従来の [#682](https://github.com/corcondor/gvqcc/pull/682) の locator-supplied 局所部品とは別に、未知支持の症候を入力とする。
- InvSqrt: [ButtsほかのRadix-8](https://www.acsel-lab.com/arithmetic/arith20/papers/ARITH20_Butts.pdf) は選択・前処理込みの古典アルゴリズム。素朴な7境界の可逆版と同一ではない。既存 [#60](https://github.com/corcondor/gvqcc/pull/60) の36Q配線実験と比較。TTでは低rankと可逆費用を別に測る。
- Chemistry: [Rubin–Low–DePrince](https://arxiv.org/abs/2602.05069)、[DF＋SPSF](https://arxiv.org/abs/2611.05603)、[既存gap continuation #153](https://github.com/corcondor/gvqcc/pull/153)、[既存固定角度射影 #400](https://github.com/corcondor/gvqcc/pull/400)。公式の対称性シフト・DFTHC入力形式を変更しない。別QROMや別ブロック符号化を同形式の費用と見なさない。

## 予算

[score_budget.py](score_budget.py) で再現可能。33.71001456→37には費用積を0.7562609015倍、すなわち24.3739%減らす必要がある。DQI 889Q・260kかつR同等なら、InvSqrtとChemistryを均等に各2.9672%減。同じCで36→34QにできればChemistryは0.3078%減で足りる。逆に36QのCが不変ならChemistryは5.8463%減が必要。三課題未採用の仮定を合算した数値は、公式実測スコアではない。

追加の基準再生は [baseline_scope.json](baseline_scope.json)。元の36Q KMBのSHAを照合後、変更なしのInvSqrt verifierで全3133452入力を各1回、両saltでPASS。今回の費用は60091.934385／60091.760750。過去原票の各入力64回（200540928ショット）と混同しない。verifier SHA-256: ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a。Nativeバイナリ SHA-256: d965e0ad42e7e3a147d4b28d6971a517f772dd79795cfc364be2fe9ffe3a7b80。

## 実回路・実装結果

| 方式 | 生成したもの・検証 | 判定 |
|---|---|---|
| [DQI 評価点](https://github.com/corcondor/gvqcc/tree/3f48c1ead3818f0554c5d427850b323692d729f8/research/dqi-wb-evaluation-20261211) | 840Qの基底変換は92,675命令／0 paid。生症候からの第1射影更新は871Q・30,956 paid/方向（往復61,912）、Native 256件で不一致0。 | 全70点の再帰、マスク位相・逆計算を含む全DQIは未達。 |
| [InvSqrt 高基数](https://github.com/corcondor/gvqcc/tree/c66d94dadf2b758d569605e55e56e8a9ecbf77f4/research/invsqrt-radix8-exact-residual-20261211) | 211Q・56,826 Toffoliの厳密剰余radix-8全KMB。公式検証器で範囲限定32,768ショット/ saltを両方PASS。 | 回転合成込み12,031,339.85、同条件の36Q親60,094.11。論文のprescale付き冗長桁丸めそのものは未実装。 |
| [InvSqrt TT](https://github.com/corcondor/gvqcc/tree/e7c3b0e7eb67b1c39c85398d43f59eb6b5a56a8b/research/invsqrt-qtt-phase-20261211) | 31Q全KMB、区間別rank≤4。公式検証器で全入力を各1回、両salt PASS。 | 69,440 Toffoli＋28,997細回転。費用9,389,347.58で不採用。rankの低さが回転数の少なさに直結しない。 |
| [Chemistry SOS](https://github.com/corcondor/gvqcc/tree/6b122ff386b78e2c3e865addee01088474b27ad4/research/chemistry-v2rdm-projector-20261211) | 親の既存15 KMBを維持し、射影空間で別のC44係数を3組生成。正確な親は両salt各78,016 PASS。 | C44候補は公式e2が45.5068 / 21.3515 / 21.3398 mHa、全FAIL。v2RDM双対からの一般的な新規DFTHC再最適化は未達。 |
| [Chemistry 混合QROM](https://github.com/corcondor/gvqcc/tree/f8b5940f35c74eab429c44639be9581920821f06/research/chem-mixed-shared-qrom-20261211) | 同じDFTHC上で疎・密の共通キャッシュを15本の新規KMBに実装。公式両salt各78,016 PASS。 | ANGLE 128→126Qでも全体405Qは不変。3185→4538 Toffoli/片道、総費用+21.15%。 |

## 続ける条件

Chemistryの公式入力は E_gap > 3.914898。v2のE_gapはこの下限まで約5×10^-11 Haで、同じΛのままギャップを15%削る案は公式条件外。[公式同一ハッシュの仕様](https://github.com/corcondor/gvqcc/blob/e8c0efccc5161a2bd80edd72807e845f06bdb637/chemistry_current_contract_provenance.md)。TとQとギャップを保って3%減らすには Λ≤265.84926、またはΛとQを保つなら全体T≤12408が必要。混合QROMだけで3%を目指す場合は片道2,993以下が目安。固定の拡張Gramを保存する限り、その二体分だけで268.51403の下界がある（数値評価）。新しいGramでの再学習か、全体T/Qの低減を測る。

InvSqrtでは、現実の幅を保ったまま桁の古典前処理を移植するだけでは足りない。短残差の可逆符号化を示すか、TTの数値を少数の共有出力スライスに落としてから回転を付ける。直接の積項展開を繰り返さない。

37点到達・基準超え・実測上の合成改善はいずれも未確認。局所ゲートの削減や探索棄却を採用に数えない。
