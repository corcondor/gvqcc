# Chemistry ANGLE の三つの選択を二つにできるか

[PR #702 の固定点](https://github.com/corcondor/gvqcc/tree/c32ac788cc0efa357ae57aba4c43cf0e7c5b9ac2/research/chemistry-h131-128q-20261224) のうち、Bank 2, 3, 4, 6, 8, 9, 10, 12, 13, 14 を調べた。アドレスを $16y+x$ とし、低位の列 $x$、高位の行 $y$ とする。ここで $x_3$ は各 Bank で選択積が3本ある列を表す。アドレスの第3ビットとは区別する。

**固定した頭部と尾部の間で選択値だけを圧縮するには、10本すべてで少なくとも5種類の値が要る。** 旧選択値を任意の非線形関数で再符号化する範囲での結果である。各クラス内の補正を独立に許す緩和での最小値が5となった。さらに、最大の40行と12行の旧クラスを各一つ分割せずに保つ場合には、他の24行を行単位で組み替えても2ビット化できない。この条件を外せば、より短い回路が存在する可能性は残る。

## 1　値表から復元する空間

定数、11本のアドレス、前の5語の各上位2ビットの XOR、作業線に書く CCX の積をまとめた列のリストを $A$ とする。全1,219アドレス上で計算する。5語×6ビットの差を $D$、出力へ直接書く CCX の二入力を $f_j,g_j$ とする。各 Bank で次を実データから確認した。

- すべての $f_j,g_j$ が $A$ の線形包に属する。
- $A$ に $f_jg_j$ を追加した列は一次独立で、$D$ の各ビットが一意に展開できる。これから積の書込方向 $s_j\in\mathbb F_2^{30}$ を取り出す。
- 各列 $x$ の外側への制限写像を $R_{\bar x}$ とすると、$\dim\ker(R_{\bar x}|_{\langle A\rangle})=4$ となる $x$ が一つだけある。これが $x_3$ である。核は列指示子 $e_{x_3}$ と同列の選択積3本で張られる。全例で $x_3\ge3$ なので、最後の3アドレスを含まない76行の列になる。

$A$ のうち選択3本を除く基底とその関数値、積ごとの書込方向、選択を除いた尾の入力と出力の線形項を固定する。選択入力3本の係数をゼロにした状態の二入力を $p_j,q_j$、その状態での出力と要求出力の XOR を $R$ とすると、$R$ は $x_3$ の外側で厳密にゼロである。制御へ列指示子の定数倍を足す自由は以下の補正に含まれる。

## 2　クラスを合併できるか調べる

新しい選択値が同じ行を一つのクラス $C$ とする。クラスごとに尾の二入力に定数 $a_j,b_j$ を加えると、積の差は

$$
 (p_j+a_j)(q_j+b_j)+p_jq_j=b_j p_j+a_j q_j+a_j b_j.
$$

最後の項と自由な線形出力の変化は、まとめて任意のクラス定数 $c\in\mathbb F_2^{30}$ として許す。この緩和での整合条件は、すべての $y\in C$ について

$$
 R(y)=c+\sum_j s_j\{b_j p_j(y)+a_j q_j(y)\}.
$$

係数行列 $L_C$ と拡大行列の階数が一致することが必要十分である。これは [第XVII部の観測・復元](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v17/core.tex) にある、許す変化を先に決める考え方を、二元体の線形系で具体化したものになる。像に入らない場合、左核から補正が変えられない観測を1本取り出せる。$c$ は実際にはクラス間で制約されるため、この検査を通過しただけでは回路を得られない。

旧3ビットの値が等しい行の集合を分割しないとする。非空の旧クラスは6または7個である。クラス集合 $S$ の分割を列挙する際に、先頭を含む合併 $C\subseteq S$ だけを一度ずつ試す。上式を満たす合併を「可」と記す。分割数の生成多項式は

$$
 P_\varnothing(z)=1,\qquad P_S(z)=z\sum_{\min S\in C\subseteq S,\ C\text{ 可}}P_{S\setminus C}(z).
$$

この計算では候補のビットラベル順序を数えない。10本とも4次以下の係数がすべてゼロとなった。別に3ビットから2ビットへのランク2の線形写像の核7通りを各 Bank で確認し、いずれにも合併不能な対があった。

| Bank | $x_3$ | 旧クラスの行数 | 5クラスで可の分割数 | 40行と12行を固定する組数 |
|---:|---:|---|---:|---:|
| 2 | 15 | 40,12,12,4,3,3,2 | 7 | 2 |
| 3 | 14 | 40,12,12,5,4,3 | 3 | 2 |
| 4 | 15 | 40,12,12,6,4,1,1 | 6 | 2 |
| 6 | 12 | 40,12,12,7,3,2 | 3 | 2 |
| 8 | 15 | 40,12,8,6,4,3,3 | 10 | 1 |
| 9 | 13 | 40,12,12,5,4,2,1 | 7 | 2 |
| 10 | 11 | 40,12,12,6,4,2 | 3 | 2 |
| 12 | 11 | 40,12,12,7,4,1 | 3 | 2 |
| 13 | 13 | 40,12,12,4,4,3,1 | 6 | 2 |
| 14 | 11 | 40,12,12,6,3,2,1 | 7 | 2 |

## 3　行を組み替えても消えない長方形差

40行の旧クラスを $A_0$、12行の旧クラスを一つ選び $A_1$ とする。この2組をそれぞれ分割せずに新しい値に割り当てる。全19組で、両者を同じ値に割り当てられず、残る24行はどの1行をどちらに加えても不整合になった。よって新しい2ビットのうち残り2種類 $B_0,B_1$ を24行に割り当てる必要がある。

各尾入力が新しい2ビットのアフィン関数で補正されるとする。全入力への補正係数を連結したベクトル $\beta$ は、各ビットの4点差分が消えるので

$$
 \beta_{A_0}+\beta_{A_1}=\beta_{B_0}+\beta_{B_1}
$$

を満たす。これがここで使う長方形恒等式である。各クラスの出力定数30ビットにはこの条件を課さない。先の線形系の $A_i$ における解を $v_i+N_i$ とする。$E$ は出力定数だけを動かす空間とする。24行中の部分集合 $J$ で $B_1$ に割り当てた行をマスクする作用素を $M_1$ とすれば、必要条件は

$$
 R_J+M_1 L_J(v_0+v_1)\in
 \operatorname{im}L_J+M_1 L_J(N_0+N_1+E).
$$

実装は $\operatorname{im}L_J$ を全ピボットで消して線形な代表を取る。最初の非ピボットで停止すると、マスクを1行ずつ XOR 更新する際に線形性を失う。$J$ に14行を抜き出し、$B_0,B_1$ を入れ替える対称性で先頭の行を固定して、$2^{13}=8,192$ 通りを全数検査した。19組で計155,648件、通過は0件である。14行への制限が既に不整合なので、どの残り10行も救済に使えない。

## 4　次の合成に使う条件

- 同じ $p_j,q_j,s_j$ で新しい選択を作る場合、最大40行の旧クラスを分割するか、12行の旧クラスすべてを分割する。どちらもしない枝は上記の検査で除ける。
- 高位空間を変える場合、非例外列への制限像と、例外列上での実際の関数を分けて保存する。例外列上の補間を変えると $L_C$ 自体が変わる。従来の不整合の左核 $w$ に対し、$w^\top(L_C+\delta L_C)=0$ かつ $w^\top(R_C+\delta R_C)\ne0$ の候補は即座に除外できる。新しい $L_C$ に対して残りの条件も再検査する。
- 他の頭部を変える、尾の出力方向を変える、選択を多段化する、測定を含む形で再合成する場合に、この5という値を適用する根拠はない。実行 paid の大域下界も主張しない。

### 再現

`ANGLE_PARENT` を PR #702 の16ファイルを展開したディレクトリに設定し、`inner.py` と `rebuild.py` を参照できる場所で実行する。Python の assert は有効にする。

```sh
python selector_audit.py > reproduced.json
```

`selector_audit.json` にクラスサイズ、各クラス数の分割件数、合併不能の証人、使用した14行を収録した。`witnesses` の第 $d$ 項（1始まり）は旧ラベル差 $d$ に対する三つ組の一覧である。三つ組の最初の2値は `labels` の0始まり添字、最後の値は係数行列の階数を表す。拡大行列の階数はこれより1大きい。

## 5　算術繊維長方形論の照合範囲

[独立公開版の目次](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/tree/main/research/fiber-rectangle) を用いた。公開版の README が示す [元の版](https://github.com/corcondor/gvqcc/tree/00020529f54db8d930f19a3db6a834a48ca57c25/research/fiber-rectangle) は `00020529`。全17部の案内、`BRIDGES.md`、第II・III部の4本の本文、第IV〜XVII部で各部の案内から辿れる英文原稿55本の TeX を取得した。各部の主張、英文要旨と定理の所在を横断して照合し、第I、II、III、XVII部の適用条件を重点的に確認した。各原稿の全証明・全ページの逐語査読、Lean の再ビルド、各部の数値検算の再実行は行っていない。以下の回路への適用は本稿での判断である。

| 部 | 原稿の主題と今回の判断 |
|---|---|
| [I](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/README.md) | 定理1の基点つき長方形で片側の自由度を除く。ゲージ同値だけでは出力、単独の行・列位相が残る。定理2・3の純度差と付値の統計量は KMB の正誤判定には使わない。 |
| [II](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/tree/main/research/fiber-rectangle/v2) | 定理6・7は極値と等号分類、定理8は欠測時の長い閉路、定理9〜12は強度と測定記録。1,219点を全直積と仮定せず、$x_3$ 列で存在する76点に限る。正逆、記録ごとの位相には別の検査が要る。 |
| [III](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/tree/main/research/fiber-rectangle/v3) | 定理13〜15では保存する特徴により圧縮損失が異なる。定理16・17では線形包の次元と同定可能性が分離する。ここでは個別の30出力ビットを全行で保持する。 |
| [IV](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/tree/main/research/fiber-rectangle/v4) | 負閉路数の次元と衝突、Hamilton 閉路の符号。集計値が一致しても区別できない配置がある。行の重みだけでクラスを併合しない。 |
| [V](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/tree/main/research/fiber-rectangle/v5) | 有向削除・縮約、二部グラフの凸包、短い観測での情報損失。クラス分割を列挙する際には重複を除き、親クラスの行を保持する。 |
| [VI](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/tree/main/research/fiber-rectangle/v6) | 複数変更の混合差、反集中と格子上の補正。2制御を同時に変えたときの交差項 $a_j b_j$ はクラスごとの定数に含める。確率的な閾値は適用しない。 |
| [VII](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/tree/main/research/fiber-rectangle/v7) | 自己回避経路和による端点双線形化。中間部を固定して両端を残す発想を参照した。無作為な完全グラフの剛性を今回の決定論的な表に移せない。 |
| [VIII](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/tree/main/research/fiber-rectangle/v8) | 開いた二端子の条件付き分配関数、非可換な転送と半辺変数の置換。出力方向を固定して左右制御を独立に残す。分配関数の識別数と paid は異なる量である。 |
| [IX](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/tree/main/research/fiber-rectangle/v9) | 三正則の制限下で交代積により次元を落とす。列を制限したとき、消える方向と残る方向を階数で分ける。係数体・演算を確認せずに交代積の消失を移植できない。 |
| [X](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/tree/main/research/fiber-rectangle/v10) | 偶奇応答、被覆、頂点削除、次数帯、交代式の障壁、森、遠距離、二重被覆。特に `barrier.tex` の木の葉数の下界は値を共有できる DAG のゲート数に適用できない。 |
| [XI](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/tree/main/research/fiber-rectangle/v11) | 低次元の有限テスト、平面と一般の消失、開いた境界の旗、グラフの制限と実現。今回14行の部分検査が十分な理由は不整合の単調性にある。立方体の判定定理は二元体の任意の回路には拡張できない。 |
| [XII](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/tree/main/research/fiber-rectangle/v12) | 境界の貼り合わせ、4・10次元の例、非負性、ポート、リムと種数。後続操作で読める成分だけを残す視点から $\operatorname{im}L_J$ の商を採る。閉じ方を変えると商も変わる。 |
| [XIII](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/tree/main/research/fiber-rectangle/v13) | リムの同一視、継続表、物理メモリ、事後選択、未知測定、適応ラウンド。クラス数の下界、線形空間の次元、実回路の同時生存線数を別々に数える。 |
| [XIV](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/tree/main/research/fiber-rectangle/v14) | 既知 POVM の次元一様の成功保証と有限次元での改善。事後選択の成功確率を HMR の期待 paid に換算することはできない。 |
| [XV](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/tree/main/research/fiber-rectangle/v15) | Hesse SIC 予想の反例、Weyl の部分族、極限補正と疎化。制限族内の厳密な最適性と全体の最適性を区別し、本監査でも固定した係数を明示した。 |
| [XVI](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/tree/main/research/fiber-rectangle/v16) | 28次元の局所証明、方向微分、7・8結果の例、削除法と上界。特定の削除法の限界から全方式の限界を推論しない。 |
| [XVII](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/tree/main/research/fiber-rectangle/v17) | `core.tex` の観測商と禁止相互作用が直接の手掛かりである。係数を二元体に固定し、定数の商と禁止された二体相互作用の消失を併用した。`cubes.tex` の平均純度と `elliptic.tex` の周波数復元には固有の仮定があり、個別のアドレスの検査を代替しない。 |

### 調査した英文原稿の索引

各部の相対パスと本文へのリンクを示す。

- v4（2本） [vectors.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v4/paper/vectors.tex) ・ [hamilton.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v4/paper/hamilton.tex)
- v5（2本） [hulls.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v5/hulls.tex) ・ [asymptotic.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v5/asymptotic.tex)
- v6（2本） [tensors.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v6/tensors.tex) ・ [lattice.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v6/lattice.tex)
- v7（1本） [rigidity.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v7/rigidity.tex)
- v8（2本） [rings.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v8/rings.tex) ・ [gates.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v8/gates.tex)
- v9（2本） [cubic.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v9/cubic.tex) ・ [examples.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v9/examples.tex)
- v10（8本） [parity.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v10/parity.tex) ・ [towers.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v10/towers.tex) ・ [plateau.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v10/plateau.tex) ・ [bands.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v10/bands.tex) ・ [barrier.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v10/barrier.tex) ・ [trees.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v10/trees.tex) ・ [distant.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v10/distant.tex) ・ [links.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v10/links.tex)
- v11（7本） [covers.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v11/covers.tex) ・ [flags.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v11/flags.tex) ・ [ternary.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v11/ternary.tex) ・ [elementary.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v11/elementary.tex) ・ [simple.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v11/simple.tex) ・ [restrictions.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v11/restrictions.tex) ・ [realize.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v11/realize.tex)
- v12（8本） [sewing.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v12/sewing.tex) ・ [ten.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v12/ten.tex) ・ [four.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v12/four.tex) ・ [slices.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v12/slices.tex) ・ [positive.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v12/positive.tex) ・ [sharp.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v12/sharp.tex) ・ [port.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v12/port.tex) ・ [rims.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v12/rims.tex)
- v13（5本） [fold.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v13/fold.tex) ・ [register.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v13/register.tex) ・ [quarter.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v13/quarter.tex) ・ [program.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v13/program.tex) ・ [rounds.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v13/rounds.tex)
- v14（2本） [universal.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v14/universal.tex) ・ [finite.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v14/finite.tex)
- v15（6本） [qutrit.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v15/qutrit.tex) ・ [lower.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v15/lower.tex) ・ [family.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v15/family.tex) ・ [tangent.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v15/tangent.tex) ・ [edge.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v15/edge.tex) ・ [walk.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v15/walk.tex)
- v16（5本） [local28.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v16/local28.tex) ・ [direction.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v16/direction.tex) ・ [seven.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v16/seven.tex) ・ [deletion.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v16/deletion.tex) ・ [bounds.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v16/bounds.tex)
- v17（3本） [core.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v17/core.tex) ・ [cubes.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v17/cubes.tex) ・ [elliptic.tex](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/main/research/fiber-rectangle/v17/elliptic.tex)
