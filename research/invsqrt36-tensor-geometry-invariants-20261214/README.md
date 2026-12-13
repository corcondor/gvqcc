# InvSqrt 36Q — 不変量・算術テンソル幾何学・Plücker下界（2026-12-14 JST）

**研究記録。採用・マージ・Kaggle提出は行わない。** Geminiの改善済み実回路と、ChatGPTの有限代数実験・理論・失敗・今後の計画を区別する。

## 1. 基準回路と既存実測（Gemini提供の原票）

対象は invsqrt36_1420_5000.kmb。SHA-256 be74d28cb413fa6fd5592fe9a413b1e9dd8a0ba54d965904b0b3c23709d42e8d。Git blob 5f53c68ce8fa503788ee1f10a0195e22ec0677ce は添付ZIP内の実バイナリと既存GitHubの親回路で一致。元の生成者 Syed Asad Ali、既存のApache-2.0 LICENSE/NOTICEを参照・保持する。

|指標|Kaggle #59769108|直前親 aac3cb2d|Gemini候補 be74d28c|
|---|---:|---:|---:|
|Q / rotations / mean T|36 / 33 / 5.5|36 / 33 / 5.5|36 / 33 / 5.5|
|ops|20616|20703|20551|
|reaction depth|1337|1337|1334|
|expected paid|1421.9375|1421.4375|1420.5000|
|expected cost|59729.518456|59711.518456|59677.768456|
|official default64|59729.55 (rounded)|59711.550441|59677.76565204544|
|official notebook64|59729.50 (rounded)|59711.501348|59677.790340985746|

差分 -0.9375 paid、-33.75 cost（提出比 -51.75）。提供原票は全3,133,452入力・全測定履歴の記号的等価性PASS、両salt各200,540,928ショット、計401,081,856ショットPASS、worst_error_over_tolerance=0.9985689384124458、worst_x=716、rotation_eps=3.034714522048628e-13。原票の再掲であって、このセッションで公式検証を再実行したわけではない。総合33.7870は他課題不変の見込みであり提出実測ではない。

[既存親実KMB・先行研究（固定commit）](https://github.com/corcondor/gvqcc/tree/41d71f40f09d015cce4363546d7cb8b485cdbfa1/research/invsqrt36-joint-annihilator-1420-20261213) の joint_search.py は既に時間方向の零化商空間・位相辞書・共同2積合成を扱う。11件の反例（q11=0,p4=0）、4095方向と81900系/辞書、208 cut rank2097、2049 nonzero R spaces の未完了探索を記録。**同じ固定局所探索を再実行しない。** 旧記録の native index/b1384 の解釈とGemini文章の区間番号は、親子間でインデックスがずれるため混同しない。

## 2. Geminiの発見（提供報告に基づく）

[13405,13932) は15入力、6 clean ancilla {q7,q9,q14,q15,q23,q30}、Y9単一非アフィン出力。P4=(1+q24)H なので Boolean ring で P4*q24=0、P5*q24=0。P10=q24+u8_20(1+P5)。13552: CCX q20 q24 q15 の依存は116状態で相殺するとの報告。Y9=q11*G6。G6は52 care rows、3 AND以下不可、3476個の4-AND解を列挙。Block C 6→5 CCX。

四積 witness（+ は XOR）:
p1=P*V; p3=(C+V+D+p1)(1+K); p2=(C+U)(C+D); p4=(1+K+V+p3)(V+D+p2); G=V+p4.
C,P,K,U,V,D = C11,P10,q19,u8_20,v8_26,q2.

順方向改善により C8 を C11消去まで保持し、報告上はb1384前方分岐廃止、13849 CCZ消滅、P6/P7再計算確率0.75→0.50、C8逆計算2→1 paid。区間22.3125→21.3750 paid。14000,14002 b1385補正除去も報告されている。
前段P4の5リテラル必須、C8は71/128 care rowsで<=2 AND解なし。b1380 (13303) は次数6で2.125 paid、既存q7を再利用。前方[3,7436)の628 CCX epoch、後方[13932,16888)の231 epochを監査。先頭[0,219) q21*q20=0利用済み。商判定[4575,4594),[4650,4672),[4737,4762)は<=2 AND解なし、[4834,4893)は47/64 care rowsで<=3 AND解なし、[6301,6350)は<=4 AND解なし。これらはGemini報告の限定された探索モデルであり、全回路の最適性ではない。

発見の動機は推定: 真理値表で偶然一致を探すより、Boolean環の零因子 P4*q24=H(q24+q24²)=0 を認識する。不要依存を消す→商空間で表現を解く→同じ4積でも可逆スケジュール、HMR、逆計算の異なる構成を比較する。Geminiの非公開思考過程は不明。

## 3. 消滅イデアルとテンソルの代表元

R=F2[x1,...,xn]/(xi²-xi)、S=到達可能集合、I(S)=ker eval_S。許容関数は G+I(S)。次数<=d の単項式評価行列 E_d により I_<=d(S)=ker E_d。p の零化空間は ker(diag(p) E_d)。等価代表元、座標、分解、測定位相、スケジュールの共同最適化を行う。

G6では新たな零式 K(1+V)(1+C+P+U)=0。a=K,b=1+V,c=1+C+P+U で abc=0、ab(1+c)=ab、(-1)^(mabc)=1。52行で成立。実回路内に冗長演算が残っているかは未確認。

|最大次数|評価rank|kernel dim|Gを実現可能|
|---:|---:|---:|---|
|0|1|0|no|
|1|7|0|no|
|2|22|0|no|
|3|41|1|no|
|4|51|6|yes|
|5|52|11|yes|
|6|52|12|yes|

最小次数4、四次以下64完成、全4096完成。欠損行: 1,4,7,13,14,26,33,36,39,45,46,58。ビット順CPKUVD。

## 4. 共同テンソル探索（再現済み）

graph tensor M(a,(b,y))=1[y=G(x)] をF2で行列化。52 care rows以外はゼロ（partial graph）、または完成したBoolean関数のgraph。6次元の3次元部分空間1395個、順序付き相補ペア714240個。完成64種類との共同探索45,711,360ケース。

- partial graph: 元の分割rank7、全分割最小5（9ペア）。完成関数のgraphとは別テンソル。
- degree<=4 completion: rank3=4、rank4=5734、rank5=290085、rank6=4014703、rank7=20373434、rank8=21027400。rank<=2なし。
- rank3 witness: (a,b,c,d,e,f)=(P,C+K,C+V,U,V,C+D)、行mask [76,76,205,76,194,76,67,67]、completion係数22。
- L=(b+c)(1+a), R=(d+f)(e+f)+d+e+f, G=e+b(c+L)(1+f)+(f+L)R。
- **5 ANDのため既存4 ANDを改善しない。** 共有L,Rを他の出口・位相で再利用できるかは未実装。rank3はF2上の指定行列化階数で、CP rank・paid・Qの改善ではない。同じテンソルを可逆変換して階数を下げたのではなく、許容代表元と分割を変更した。

## 5. Plücker/Pfaffianによる下界証明（G6上でMC=4）

次数4の最高次部分を外積4-form omega として扱い、6次元の体積形式で双対交代2-form B を得る。64完成すべて rank(B)=4。これは最高次部分のアフィン座標変換に対する不変量。4-formが分解可能なら B はrank<=2。

**補題（3 AND、一般の affine inputs）:** Boolean環で p=ab, q=(u+alpha*p)(v+beta*p)=uv+p*(alpha*v+beta*u+alpha*beta)、r=(l+gamma*p+delta*q)(m+epsilon*p+zeta*q)。p,q,rの任意のアフィン結合が出力。p²=p、q²=q を用いて展開し、rの四次斉次部分だけを外積へ移すと a∧b∧[k u∧v + t∧s]（k∈F2、t=alpha*v+beta*u、sは線形形式）となる。t=0なら自明、t≠0なら u∧v=t∧w と書ける（u,v従属時は0）。従って最高次部分は分解可能な4-formまたは0。定数やxi²=xiによる次数低下は最高次部分に影響しない。この議論は二つの最初の積が独立な場合も含む。よって次数4を3 AND以下で実現するには B のrank<=2、全4×4 Pfaffian=0が必要。3 ANDで次数5以上は生成できない。

h=e_C+e_P+e_K+e_U+e_V。E4のアフィン完成空間をRREFで求め、代表元と6 kernel basis に対して次の4汎関数を評価するだけで全完成について
B(h,e_C)=0, B(h,e_K)=0, B(h,e_D)=1, B(e_C,e_K)=1
と確定。Pf(B|h,e_C,e_K,e_D)=0+0+1=1。よって affine completion space は Grassmann cone と交わらない。既存4 AND witnessを52行で検証したので厳密な MC(G6|S)=4（六つの指定 affine inputs、非可逆XOR-ANDモデル）。
Geminiの既存C++は651 first-product quotient spaces、1,342,970 second-product candidates、quadratic span hits 0。過去実測1.37s、今回ローカル再実行1.27s。新checkerは候補列挙0、過去内部中央値0.135436 ms/1000回、今回0.133743 ms/1000回。内部時間とプロセスwall時間の比較であり厳密な速度倍率ではない。全KMB、測定付きpaid、より大きい入口や多出力への無条件下界ではない。

## 6. 一般化・新アルゴリズム（未実装）

OpenAI原著は漸近テンソルスペクトルの単調性・乗法性・加法性や幾何学的情報共有コスト、および算術近似安定性を論じる。この研究は直接定理を適用したものではなく、有限体上の厳密な商環/外積の独自応用。行列化階数は固定分割・固定テンソルの局所可逆写像で保存。分割を混ぜる座標変換や completion 変更では保存されない。通常のflattening rankを任意のテンソルスペクトル点と同一視しない。幾何学的コスト W=Σ Per(conv I)/2 log2 d と時間軸 W_time=Σ lifetime*log2 d は探索ヒューリスティックであり paid の証明済み下界ではない。

多出力Y、入口アフィン空間V0、D=(V0+span(Y))/V0、d=dim D。各ANDは最大1方向を追加するので MC>=d。d積だけなら非線形中間方向はすべてDに属する。最初の積の像が D に非零で交わらなければ MC>=d+1。care ideal で二次外積を商に写す写像 pi: wedge²(V0/const)→R_S/V0 を作り、pi(Grassmann cone)∩D≠{0} を判定する。純粋な階数だけでなくPlücker式、Pfaffian、不変量、線形制約、消去イデアルを利用。非零像条件を忘れない。d+k 積では出口にない補助方向 k を Grassmannian 上の変数として探索する。高次・逐次積は前の積を含むので、一律に二次テンソルと仮定しない。

データと測定位相を含む枝テンソル T_(y,x,m)=A_m(x) exp(i Phi(x,m)) 1[y=F(x,m)]。内部のゲージ BA^-1 A C=BC、および joint-care ideal による F→F+h、Phi→Phi+pi*m*h を利用する。ただし枝振幅、履歴、位相、出力、補助線の復元を保持し、実現可能な可逆座標変換に限定。測定履歴の独立性や到達集合の変更を無条件に仮定しない。
目標 min official_cost(Circuit(A_i,h_i,decomposition,schedule))。ピークQ、paid、T、rotations、逆計算、公式誤差を共同評価する。rank最小化は最終目的ではない。

DQI: 42積GF4096、15積GF64、99積24bit extension、84積共同テンソル解析は既存。固定非零mの Tr(mxy) は二元双線形rank12、固定係数の直接位相はClifford CZ。データ依存係数には別の費用が生じる。既存trace contractionを繰り返すのではなく複数復号段の縮約、完全乗算の発生回数削減を狙う。Chemistry: ハミルトニアン近似精度、lambda、Givens木、QROM、逆計算と費用を共同最適化。以前のjoint product局所探索は未削減。参照 [DQI tensor](https://github.com/corcondor/gvqcc/blob/main/research_dqi_ibm_microsoft.md), [84-product scan](https://github.com/corcondor/gvqcc/blob/main/research/dqi_pair_tensor_scan.py), [Chemistry](https://github.com/corcondor/gvqcc/blob/main/chemistry_joint_product_report.md)。

次の本命（研究方針、成果ではない）: [14542,16888) 複数出力加算・二乗段から、出口/測定/復元の全必要関数を抽出。zero-product annihilator を全生存線から求め、外積・Pfaffianで低積候補を排除し、残りを大域的多出力合成。36Qで実KMBを生成し、全入力/履歴・公式両saltで検証。34Q/40 paid粗位相アンカー＋残差Hornerは並列の別構造候補で、同paid仮定は置かない。幅と費用の両方の実現性が必要。

## 7. 参照・再現

- [OpenAI: Arithmetic tensor geometry (2026-12-11)](https://github.com/openai/math/tree/main/preprints/Arithmetic-tensor-geometry-December-11-2026)
- [PSL Quantum のX投稿（ユーザー提示、本文未取得）](https://x.com/psl_quantum/status/2132094024857325736)
- [関連プレプリント1（近似stabilizer rank）](https://hexagonmath.org/2612.01650v1) / [関連プレプリント2（OpenAI定理を仮定）](https://hexagonmath.org/pdf/2612.01599v1#page=1)
- [Euclidean geometry in the asymptotic spectrum of tensors, OpenAI math repository](https://github.com/openai/math)
- g6_plucker_certificate.py proofs_13527/spec_G6.h --repeat 1000 (pythonで実行)
- audit.py, graph_exhaust.cpp, joint_exhaust.cpp: README.txt に再現コマンド。Python 3.10+, C++17。
- 原始Gemini ZIP: SHA256 6b5f6a14c841b5c31eb09c741d9e6db568e0059f360cf330b31201e9cdf5eb2b。添付元アーカイブそのものはGitHubに転送できていない。保存済みKMB・証明と原票・未転送の個別ファイルは manifest を参照。
- ChatGPT元audit ZIP SHA256 4904bf7150871e35294205d1dd8f8906ac920451b86d88859d693b00cdd178ab。展開したコード、ヘッダ、原票を保存。

**今回の研究成果はG6の幾何学的下界と再現済み有限探索である。新KMB生成・公式再検証・追加paid削減は行っていない。**
