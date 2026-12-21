# ANGLE128: 3,125 paid — Bank2 の53次元共同合成と測定位相の読出し下界
2026-12-21 JST。原回路制作者 Syed Asad Ali（Apache-2.0、原書庫にLICENSE.txt/NOTICE）。このノートは構成・数学・再現手順のみを記録し、所有者の非公開3,125書庫のバイナリを公開しない。

## 1. 比較対象と証拠

親は [3,126版固定コミット](https://github.com/corcondor/gvqcc/tree/eebb82563a23a207a12700850e7de1a300fc9e98/research/invsqrt-astra-notes/angle3126-fiber-rectangle)。新しい原書庫 Chemistry_ANGLE_128Q_3125_verified.zip は3,970,992 byte、SHA-256 1bba4f09030f0fc00f122abee09a635acf51fca77100d0035ad2838ad75b672c。

|指標|親|新|純差|
|---|---:|---:|---:|
|ANGLE paid/pass|3126|3125|−1|
|公式費用（両salt）|240538757.26751667|240501605.82173175|−37151.44578493|
|ANGLE最大幅|128|128|0|
|全体幅|405|405|0|
|全体Toffoli換算|12674|12672|−2|
|命令数|437331|460161|+22830|
|反応深さ|1543|1557|+14|
|HMR/pass|1457|1456|−1|
|Bank2 paid/幅|202/128|201/125|−1/−3|

全270メンバーのCRC、269 SHA256SUMS、実KMB15本のSHAと幅ヘッダ、NPZのSHA、正規提出ダイジェストを独立照合。保存された公式両salt各78,016ショットPASS、36,570正逆遷移、all_histories=true。公式検証器の再実行を本ノートの独立監査と称しない。全3,125 paid が無条件CCXであることは Proof/fixed.json の原票による。

## 2. 旧モデルでなぜ詰まったか

アドレスを $16y+x$ とし、$x=7$ を例外の b 行とする。通常行の高位値 $h$ と b 行の値 $h'$ は対 $(h,h')$ で表現する。列 $0\le y\le76$（最終列は x=0,1,2 のみ）。演算は各成分ごとの GF(2) の XOR・積である。

通常の高位関数空間 $H$ は52次元。列ごとの線形形式 $\lambda_y$ と後段補正マスク $m$ を用い、

$$
 W=\{(h,h\oplus\lambda(h)):h\in H\}
 +\operatorname{span}_{\mathbb F_2}\{(0,m)\},\quad \dim W=53.
$$

要求するのは単なる52次元の高位生成ではなく、後段が消費する補正方向も含む53次元の共同生成。旧31次元共通核を固定すると、列 $y=1,20,23,60,70$ で通常行と b 行を区別できない。一致する関数の集合はXORと積で閉じているので、その集合内の因子だけを掛け合わせても差は作れない。これは固定した生成モデルにおける障壁であって、一般の回路に対する不可能性ではない。

両制御の変更で製品の差は

$$
 (u\oplus e)(v\oplus f)\oplus uv=uf\oplus ve\oplus ef.
$$

通常行、例外行、終端補正の条件をこの同じ式で解く。片方が通常行と例外行で異なる列で他方をゼロにすれば積差は消える。この条件を利用して因子の候補空間を構築する。

## 3. 具体的な成功経路（固定条件を変えた探索）

### 3.1 射影の変更

補正マスク候補4,921件中、5障害列で差が出るものは174件。ただし二体項を変える候補が多い。そこで障害列とは**別の5点**、b 行の y=0,1,2,3,4（アドレス7,23,39,55,71、すべて一体項）を一時的に制約射影から外す。他の点と全二体項に元の拘束を残す。ラベル16通りから初期補正積が成立するもの4件、採用ラベル2。4件は独立とは限らない。

48次元まで生成後、第49方向で列60を区別。第50方向を作り、第51方向で列20,23,70を同時に区別。さらに2積で目標53次元が満たされた。以前47次元付近で止まった同じ固定制約を再走するのではなく、許容される物理角度語を自由度として取り込んだ事例である。

### 3.2 二端子縮約と GF(2) 消去

候補因子 $u,v$ の通常行/例外行を $(u_0,u_b),(v_0,v_b)$ とする。通常行で $\pi_H(u_0v_0)=0$ が必要（$\pi_H$ は H による商への射影）。固定列では

$$
 u_b v_b\oplus u_0v_0\oplus\lambda(u_0v_0)\oplus\eta m=0
$$

を課す。$\eta$ は補正方向係数。これは条件の数学的表現であり実装は列別に許容条件を記録する。射影外5点は後で新角度語として戻す。

$\lambda$ の支持と5つの射影外列を除き、m=0/1の集合に分け、因子のゼロ条件を線形消去する。定数込み26・32基底。各基底対の積から通常Hへの剰余と二行の整合条件を表にする（Research/Bank2/eq2.py）。一方を固定すれば他方の係数は線形になるため、左右の選択を全直積列挙するのではなく、片側25自由ビットをGray順に列挙してもう片側をGF(2)消去で解く（twin.cpp）。

実際の保存された証人：第51方向順序番号27,025,616、選択マスク55,726,264と3,551,962,875、障害列の差の5ビット表示22。ここで20,23,70を同時に分ける。追加2積で53次元完成。

擬似コード:
~~~text
P,Q = bases satisfying zero conditions
precompute P_i*Q_j, projected residual and column constraints
for a in GrayOrder(25 free bits):
    update L_a using one changed basis-product table
    solve L_a b = required residual over GF(2)
    test every fixed-column condition and independence of new direction
retune projected-out one-body values jointly with suffix correction
regenerate actual gates; verify data, all measurement histories and workspace
~~~

### 3.3 物理配置・paid会計

親の積番号75,76,199を除く。再合成保持積は最初18＋続く25＋接続8＋混合24＋行選択4＝79。終端は親から199を除いた121積に方向 0x4 の1積を加えて122。方向 0x2000002 は保持側に生成。合計79＋122＝201 paid。保持する関数と終端が読む座標を共同設計したためBank2幅125Qに収まった。出力マスクは7bit語の上位2bit XORタグを外した6bit×5語。

45次元までの前半を固定し、残り8方向の値を射影外5点で共同決定する。best5.py の単独物理誤差は探索の順位付け近似にのみ使用し、採用判定は係数再調整と公式検証。ch45.json は53bit差、30bit出力差、末尾積補正、単独見積りを格納。最終パラメータ Build/solution2.json、命令対応 Build/pc2.json。

## 4. 物理係数と測定位相 — 本当に減った量

埋め込まれた旧NPZ（SHA 60cb8ad40f3f38e623b4d39a2311048dbddb28f6337a93cea9dc8ba9506580b9）と新NPZの実比較で、W 40,566成分、H2_I 405成分、angle_words 234語を変更。角度語が異なるのは上記5アドレスだけ。U,H1_I,Hsym_lower,tree_edgesと二体項全1,143行は不変。上位2bit XORタグ不変は保存progress原票による。したがって旧角度表そのものへの完全同値とは主張せず、新角度表への全域一致を認定する。

公式費用 $C=\lambda_{\mathrm{eff}}TQ$。
- $\lambda$ は46.86151628930554→46.86167341270181（+3.35293 ppm）。
- 同じ親 T=12674, Q=405 で係数のみ変えれば費用 **+806.50967936**。
- その新係数でTを2減らす寄与 **−37957.95546429**。
- 合成すると **−37151.44578493**。Bank2局所の幅125Qは全体Q=405を変えない。

Bank5/7/11の13箇所は変化した角度表で測定位相を再合成、追加paidなし。物理誤差error_1=0.019999999979999246,error_2=0.019999999979999877。0.02まで約2e−11しか余裕がないのでNPZを丸めない。

## 5. 13切断の読出し下界の数学

$\Omega$ を1219アドレス×正逆2（2438点）とし、測定線を除き定数1と生存線の関数空間を $V$ とする。高位ラベルごとに一定な関数空間 $A$ を用いて $K=V\cap A$，$d=\dim V-\dim K$，$s=\dim\operatorname{span}\{kk':k,k'\in K\}$。

共通のr本の線形結合から定数・線形・二次の位相を作るとき、評価空間の次元Dには

$$D\le s+tr-t(t-1)/2,\qquad t=\min(d,r).$$

証明：読出しの基底を変えて V/K で独立なu本とK内のr−u本に分ける。Kのみを含む項は高々s。ほかの項はu個の一次、u(r−u)個の交差積、u(u−1)/2個の相異なる二次積である。ブール二乗は一次と一致。和はur−u(u−1)/2でu≤tの範囲で非減少。よって上式。これは全符号表を生成するための必要条件であり、達成は別の階数証明書で検査する。

|HMR番号（0始まり）|Banks|dim K|d|s|r−1の上限|最小r|報告階数|
|---:|---|---:|---:|---:|---:|---:|---:|
|49|5,7,11|92|36|167|2417|81|2438|
|50|7,11|92|35|167|2407|82|2438|
|51|5,7,11|92|34|167|2428|84|2438|
|52|5,7,11|92|33|167|2411|85|2438|
|59|7,11|85|33|160|2437|86|2438|

HMR59は $160+33\cdot85-528=2437<2438$。86本で2438の達成証明書が保存されている。52と59のdは33のままでもsが167→160に落ち、単に167ラベルで評価しては1次元不足を発見できない。

**境界**：ここでの下界は全符号表を同一座標で補正する固定切断モデルであり、特定の実際の位相残差fが85本で不可能とは限らない。また読出し線形結合の作業線・CNOTゲート費を含まず、回路全体の86Q/paid下界ではない。採用回路の位相展開は Build/phase_rebuild.py で直接生存線上に合成した別の実装である。量子測定の事後選択成功率をANGLEのpaid割引には使わない。

## 6. 次の厳密な探索（未実施の提案）

实际の位相fを評価する行列Cの左零空間Uに対し、$Uf=0$ iff $f\in\operatorname{im}C$。普遍階数2437の実際の不足を確定するならrank[C|f]または $u^TC=0,\ u^Tf=1$ の双対証人を出す。余次元1の場合、追加候補vの新しいZまたはCZが許されるとき、$u^Tv$ または $u^T(v\land x_i)$ が1なら欠損方向を供給する。そこで span{u,u AND x_i} を前計算してドナー候補を一括検査できる。全二次特徴が既に許されている場合の可逆アフィン座標変換は二次空間を不変にするため、非零障壁を破らない。単なる線名変更と新しい読出し関数を区別する。

一体項5アドレスは旧/新の32組で固定合成族のアブレーションが可能。論理側は最小の矛盾証明と生成階数を記録。物理側は固定された係数と同じ固有値割当てのもとで旧残差R、更新 $\Delta_i=c_i(v_iv_i^T-u_iu_i^T)$ を用いて
$$\|R+\sum_{i\in S}\Delta_i\|_F^2=\|R\|_F^2+\sum_{i\in S}2\langle R,\Delta_i\rangle_F+\sum_{i,j\in S}\langle\Delta_i,\Delta_j\rangle_F.$$
5×5内積表で32マスクを評価できる。ただし固有値マッチング・係数W/H2_Iが変わる場合は残差を再生成する。論理の候補・物理固定係数検査・全refit・公式採用は別段階。この32組の実データ検査はまだ実施していない。

Bank12は26/30次元、Bank1 225paid/135Qは幅超過、未採用。3,120まで追加5 paid純減、既認定の3,125を親とする。

## 7. 再現可能性

原書庫の作業コピーにて（既存の実験者が実行済みとする手順。独立照合では新規公式再走なし）:
~~~bash
sha256sum -c SHA256SUMS
bash replay.sh
bash check_readout.sh
bash Research/Bank2/verify.sh
# 必要な場合のみ、過去探索の再生：verify.sh --full
# 公式の新規実行は別出力で。配布 verifier/FeMoCoデータが必要。
bash Validation/validate.sh dfthcsos new-proof /path/to/official_verifiers/dfthcsos/verify.py
~~~
Python 3.12.16、NumPy 2.3.5、SciPy 1.17.0、KickMix 1.0.0、GNU C++17。Proof/readout.json の inputs は各物理線マスク、coefficients は定数・一次・辞書順二次積の順。実KMBとNPZの正規提出ダイジェストを独立確認するコード:
~~~python
import io, hashlib, zipfile, json
with zipfile.ZipFile("Chemistry_ANGLE_128Q_3125_verified.zip") as z:
    assert z.testzip() is None
    for line in z.read("SHA256SUMS").decode().splitlines():
        expected,name=line.split(maxsplit=1)
        assert hashlib.sha256(z.read(name.removeprefix("./"))).hexdigest()==expected
    exact=json.loads(z.read("Proof/exact.json"))
    h=hashlib.sha256()
    for i in range(15):
        b=z.read(f"dfthcsos/angle_k_{i}.kmb")
        item=exact["banks"][i]
        assert hashlib.sha256(b).hexdigest()==item["sha256"]
        assert int.from_bytes(b[17:21],"big")==item["width"]
        h.update(b)
    npz=z.read("dfthcsos/submission.npz")
    assert hashlib.sha256(npz).hexdigest()==exact["npz_sha256"]
    with zipfile.ZipFile(io.BytesIO(npz)) as a:
        for k in ("U","W","H2_I","H1_I","Hsym_lower","tree_edges"):
            h.update(a.read(k+".npy"))
    digest=h.hexdigest()
    assert digest==exact["submission_sha256"]
    for salt in ("default","notebook-verification"):
        r=json.loads(z.read(f"Proof/{salt}.json"))
        assert r["submission_sha256"]==digest and r["status"]=="PASS"
        assert r["verified_shots"]==78016
    print(digest)
~~~
親canonical: b9fd5e3b070dca8e5d83b69edd3e65f236a7dced5b02942175c71c0dbb9ea73a
新canonical: 2286bf631868115d986203ba7966630dd93c88566cf7b2a27fc16386f2606c91
新NPZ: e5627f56dc898fbb00701ed4f24bdc218adfe35ac552f027914c85bbcac1a2b1
Bank2: 0d8bc2e4de208bd415a11b7770202f37a22b5f17dc26c38721e8b8a536581ea4

関連研究：[長方形不変量 PR #694](https://github.com/corcondor/gvqcc/pull/694)、固定参照コミット3820f6a22d66102df85c4d0529d904cfe285fb23（第VIII部およびXIV–XVI部）。本ノートは既存回路に適用した有限モデルとその検証であり、一般測定理論の新しい最適値や全回路最適性を意味しない。
