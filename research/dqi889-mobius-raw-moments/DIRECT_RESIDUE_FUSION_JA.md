# 生症候の随伴位相と900Q親回路への接続

## Laurent商の随伴評価

GF(4096)の多項式基底は \(\mathtt{0x1053}\)、非零点は \(x_i=2^i\) の4095点とする。生症候 \(s_j=\sum_i e_i x_i^{j+1}\) から、形式 Laurent 級数 \(R(X)=\sum_{j\ge0}s_jX^{-j-1}\) の商列を求める。

\[
R_i=\frac1{Q_i+R_{i+1}},\qquad
Q_i=(1/R_i)_{\ge0},\qquad
T_i=\begin{pmatrix}0&1\\1&Q_i\end{pmatrix}.
\]

\(R=P/D=\sum_i e_i x_i/(X+x_i)\) は合法入力上で既約である。商 \(Q_i\) の次数 \(k\) は、分母次数と分子次数の差に等しい。逆数から商を抜くと、残りの分母次数は \(k\) だけ減る。末尾の精度を \(L\) 語とすると、最初の非零値までの \(k-1\) 個の零と、それに続く \(k+1\) 個の商係数を取り出し、残りの \(L-2k\) 語を次の段に渡す。したがって各合法入力で \(\sum k=\mathrm{wt}(e)\le35\)。Hankel行列の首座小行列の非特異性を仮定しない。 [Brent, Gustavson, Yun, 1980](https://maths-people.anu.edu.au/~brent/pd/rpb059a.pdf)

回路は商の係数を \((\ell_j,c_j)\) の35組に詰める。\(\ell_j\) は商の末尾にある最高次係数とし、それ以外では零とする。商内の \(c_j\) は低次から格納する。一段の逆数は定数係数を1に正規化し、切断環で \(H\mapsto H^3\mapsto H^{15}\mapsto H^{255}\) として求める。正規化とその解除で必要な体の逆元も回路内で求める。処理済み次数 \(t\) は6量子ビットで保持し、絶対位置 \(p\) で新しい先頭値を見つけたとき \(t\mapsto p+1-t\) とする。直前と今回のブロック末尾から \(p\) を一意に復元できるので、分岐フラグとカーソルを消せる。

公開点 \(x\) では \((A,B)\) を \((0,1)\) から下段行として進める。形式微分を行の随伴 \(W=A B'+B A'\) に縮約する。

\[
 (A,B,W)\longmapsto
 \bigl(B,\ A+Q_i(x)B,\ W+Q'_i(x)B^2\bigr).
\]

偶奇Hornerで商ごとの \(Q_i(x),Q'_i(x)\) を点ごとに読み、商の係数はその点の逆計算で戻す。全積を \(\bigl(\begin{smallmatrix}U&P\\A&B\end{smallmatrix}\bigr)\) と書けば、\(\det=1\) より零点で \(PA=1\)。従って

\[
 B(x)=0 \Longrightarrow
 \operatorname{res}_{X=x}R=\frac{P(x)}{B'(x)}
 = W(x)^{-1}, \qquad
 e_x=(xW(x))^{-1}.
\]

回路は \(B(x)=0\) のフラグの下で \(e_x\) の12成分と公開マスクを内積し、位相を加える。分子・分母の全係数配列と、連続症候を運ぶ117区間が消える。マスクは読み取り専用で、公開点の順序と固定体定数だけをホストが決める。任意マスクの随伴は、誤りベクトルの各座標における線形汎関数の和である。CartierとBostan–Moriは無限遠で同じ有理級数の係数を抽出し、今回の読み出しは有限点の単純極で行う。 [OpenAI, VP and VNP are different, §5](https://github.com/openai/math/blob/e07100d36b22bcf8bb759f2f1abc7976ba472e47/preprints/VP-and-VNP-are-different-November-23-2026/build/Paper.tex) · [Bostan–Mori, 2020](https://arxiv.org/abs/2008.08822) · [Jordan et al., DQI](https://arxiv.org/abs/2408.08292)

### 可逆ABIと検証範囲

- 840量子ビットに \(S_0,\ldots,S_{69}\) を保持する。点評価では \(A,B,W\) の36量子ビットと、マスク済み乗算入力およびフラグの13量子ビットを使う。
- \(B(x)=0\) のときに限り \(B\) を逆元計算の作業線として使う。このフラグの外では出力位相を抑止し、同じ逆元回路を二度実行して作業線も元に戻す。
- HMRで消す一時AND \(a b\) の測定結果を \(m\) とすると、誘起される位相 \((-1)^{m a b}\) は、同じ条件のCZで消える。公開マスク \(E_0,\ldots,E_{4094}\) と、13古典作業ビットは復元対象に含める。 [Gidney, 2018](https://quantum-journal.org/papers/q-2018-06-18-74/)
- 階数1マスクの既存2入力は同じ32係数に衝突するが、最初の生症候が230と4010で異なる。そのマスクでは両位相が0となる。加えて、同じ2行に1座標の識別マスクを与え、位相0/1を区別できるケースも含める。 [元の反例](cartier_abi_receipt.json)
- Leanは上の行・留数の恒等式、偶奇Horner、カーソル、マスクの加法、保持したANDのHMR補正、衝突による復元不能を検査する。有限体モデルとKMBの全ゲートを同一のLean定理で覆う試験は別の範囲である。 [Lean原票](direct_residue_lean.log)

生症候から商への片道で4,269,820 paid。全公開点の固定スケジュールでは1点につき17,259 paidを使う。入口・出口を足した計数は \(2\times4,269,820+4,095\times17,259=79,215,245\)。全係数展開を除いた一方で、各点に商の評価と逆計算を繰り返す費用が支配的になった。前の55,353,000 paidを23,862,245上回り、10,000 paidはこのスケジュールで未達。

単体の全点Native試行は78件で先頭640点まで処理し、商の復元と作業線の消去を127点ごとに照合した。先頭640点の位相側で11,045,760 paidを計上した。予算超過が明らかになったため、この経路の全点試行を終了し、指定された900Q親回路との融合を通しで検証した。別試行の独立した点ごとの位相照合は、ストレージの不足により先頭384点の進捗を記録した段階で中断した。

公開点を4つに絞った試行では、同じ78件の入口から出口までNativeで実行し、位相と生症候・補助線・公開マスク・古典作業線の誤りは各0件。8,608,676 paidで、全4095点を評価した結果は含まない。 [途中計数](direct_residue_partial.json) · [4点の往復原票](direct_residue_smoke.json)

## 900Qの5a485088に接続する位相

依頼で指定された親は、既存8チャート全KMB \(\mathtt{5a4850885ac1a8860de264cc52aaeb4315084fe9e88b4637c609a231882dc831}\)。親には既定saltで復元22・位相0、notebook saltで復元26・位相1の既知誤りがある。315,072 paidは目標値。共有された別の高スコアZIPの \(\mathtt{091097cf}\) は900Q、公式平均315,833.10997 / 315,834.10628、各102,400件の復元・位相が各0だった。ZIP内の `dqi.kmb` を展開せずにハッシュを読み、公式原票の \(\mathtt{091097cf3e3817009474ae3d5dbf742a3227e050d1deacef1a690989fa63fa6c}\) と照合した。 [関連する900Q研究](https://github.com/corcondor/gvqcc/pull/663) · [315,072の再現状況](https://github.com/corcondor/gvqcc/pull/676)

公開アンカー \(a\) を固定し、\(m=M_a\) と置く。\(\operatorname{Mul}_{c}\) を体要素 \(c\) による線形乗算の二進行列とする。親には公開マスクの剰余だけ渡す。

\[
   M_j^{\mathrm{res}}
    = M_j+\operatorname{Mul}_{x_j/x_a}^{\mathsf T} m,\qquad
   \phi(S,M)=
     \langle \operatorname{Mul}_{1/x_a}^{\mathsf T}m,\ s_0\rangle
       +\phi(S,M^{\mathrm{res}}).
\]

入口で \(\operatorname{Mul}_{1/x_a}^{\mathsf T}m\) を古典作業線に写し、第一項の位相を生症候に付ける。アンカーの剰余マスクは零。以降のマスク更新は \(\operatorname{Mul}_2^{\mathsf T}\) の反復で進める。多項式基底では線の巡回割り当てと3個のXORで1点進む。既存親KMBを挟み、出口で古典XORを逆順に適用して公開マスクと追加12古典ビットを戻す。入口と出口の追加は0Q・0 paidである。親本体が担うのは剰余マスクの位相と復元である。

### 完全KMBのNative測定

融合KMBの生SHA-256は `98b3a8679a33ab1ee4f3758bb650be5ca5e53e23b4189945253a3c9234d199f8`。900Q、853,446,936命令、静的318,457 paid。親との差は122,880命令、0 paidである。当初の行列を点ごとに展開する入口・出口は589,860命令だった。原始元による反復で追加466,980命令を削減した。

保存した圧縮KMBを読み戻し、展開後7,361,197,485バイトのSHA-256が、親ファイルから再生成した命令列とNativeの実測に使った命令列に一致することを確認した。 [圧縮・展開照合の原票](fusion_5a485088_artifact.json)

| Native入力 | 件数 | 平均実行paid | 症候復元誤り | 復元済み入力の位相誤り |
|---|---:|---:|---:|---:|
| 親の通常回帰と同じ入力 | 256 | 315,763.13671875 | 1 | 0 |
| 全重み・階数1反例入り | 256 | 279,251.50781250 | 22 | 1 |

両パネルとも親との症候・量子作業線・マスク・位相の差分は各0件で、補助線と公開マスクの誤りも0件。階数1の反例2件と識別マスク2件は位相が \((0,0,1,0)\) で、4件とも完全復元した。通常パネルでは315,072を691.13671875 paid超える。融合KMB自身の公式salt測定は未実施。 [Native原票](fusion_5a485088_native.json) · [入口・出口の単体Native原票](direct_mask_seam_receipt.json)

### 再現

既存の `PhaseTape`、GF線形演算、5a485088の `folded_runtime.py` と `native_gray.dll` を使用。親のレジスタ表と全列を照合し、入口・親・出口を結合した同一の命令列から完全KMBのSHA-256を計算する。Native再生はその同じ列を同じ順序で渡す。既定はSHAと原票を出す。`--kmb` を指定すれば新規ファイルを出力し、拡張子 `.zst` で圧縮する。

`$layout` は親の生成器ログ。親の再現用ZIPを展開した場合は `dqi-315072/layout.log` を使う。`$tools` は同梱の `dqi-315072`。`$dll` は親の手順で作る既存KickMix DLL。

```powershell
python -B direct_mask_seam.py --out direct_mask_seam_receipt.json
python -B fuse_5a485088.py --parent $parent --layout $layout --existing-tools $tools --engine $dll --receipt fusion_5a485088_native.json
lean +leanprover/lean4:v4.35.0 -DwarningAsError=true DirectResidue.lean
```

親の作成者は Syed Asad Ali。親と付属コードのライセンスは同梱された Apache-2.0 とNOTICEを適用する。
