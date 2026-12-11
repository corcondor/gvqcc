# DQI 37点研究線: 評価点空間のWB/FMA入口

**研究用。全DQI・提出物ではない。** 生の70症候から、評価点70個への変換と、入力に依存する最初のWBランクピボットを物理回路化。残り69点の可逆処理、PとBの取り出し、任意公開マスクの位相作用、公式評価、Leanは未実施。既存の889Q短縮版は変更していない。採用・マージ・Kaggle提出なし。

| 実KMB | 量子幅 | 命令数 | 1方向の実行paid |
|---|---:|---:|---:|
| 生症候からWB評価値へ（線形） | 840Q | 92,675 | 0 |
| 初回ピボットまで（正規化座標） | 887Q | 662,041 | 234,090 |
| 初回ピボットまで（ゲージ座標） | 871Q | 179,437 | 30,956 |
| 同ゲージ逆回路 | 871Q | 179,437 | 30,956 |

正規化座標とゲージ座標は異なる可逆表現であり、同一出力ビット列の gate-only 改善ではない。後段がゲージを消費できる場合、初回の往復は 61,912 paid。既存回路に差し込んだ計測ではなく、37点または260k達成ではない。

## 生症候とWB式の同値性

F=GF(4096), a≠0, S_j=Σ e(a)a^j (j=1..70)。Aは64点の非零加法コセットと別コセットの6点。V_A=∏_{a∈A}(X−a)、Z=(X^4095−1)/V_A。S_j=Σ_{a∈A} t(a)a^(j−1) を定める固定Vandermondeに対し、r(a)=t(a)/a、X^4095−1の微分より Z(a)=1/(a V_A'(a))、よって y(a)=r(a)/Z(a)=t(a)V_A'(a)。

rをA外で0とし、r−e の全非零点補間をUとすると、最初の70モーメントが0なので deg U≤4024。真のロケータPについてP UはA外でゼロとなり、B=P U/Z、deg B≤deg P−1、B(a)=y(a)P(a)。逆に deg W≤35、deg N<deg W の解を取ると WU−ZN の非零点での値は −We。deg(WU−ZN)≤4059 なので最初の35モーメントが0。Weの支持は高々35点、非零点のVandermondeにより We=0。したがってWは真の支持を含み、最小次数でPが一意（定数倍まで）。支持点がAと重なっても、P,Bの公約数の消去を根拠にしないため成立する。

## 実回路の構成

- E=固定評価変換。等長の加法コセットでは V_left が反対側コセットで一定になることを利用し、in-place remainder/quotient と加法FFT型再帰を用いる。命令列を転置して E_field^(-T) を計算。GF(2)ビット行列転置を有限体の転置へ対応させるため、前後にトレースGram変換を入れ、最後に V_A'(a) を掛ける。全840基底ベクトルでビット同値、CCXゼロ。
- 初回で p=y_0。p≠0なら低ランク行がピボット、a_j≠a_0で t=a_j+a_0、残差対は (t y_j,p+y_j)。p=0なら逆の行がピボット、対は (y_j,t)。ゲージ版は p を保持し、他の点を z_j=inv_0(y_j)+inv_0(p) に置き換える（inv_0(0)=0）。有限比は p≠0で (p/t)z_j、p=0で t z_j。無限大の予約値はそれぞれ inv_0(p),0 で、有限比の通常コードと衝突しない。GF(4096)→GF(64)→GF(8) のノルム塔を使い、共通 inv_0(p) を一度だけ計算・消去。初回全体で138回分の直接GF(4096)可変積を回避。
- 端子: q[12i..12i+11] little-endian polynomial bits (mod 0x1053)、登録名 S0..S69、S0はS_1。871Q型のq840..870は初期・終端0。クラシカルビットも公開Eレジスタも位相命令もない。実在900Qの散在配線へ未splice。
- Native KickMixを実KMBからロード。各版のNativeパネルは256件（全重みを含む252合法例＋特異座標4試験）。前進値・逆向き復元・全補助線・無位相の検査で誤り0。ゲージ版は同じKMBを独立bit-sliceで再生し、逆元全4096入力を別途照合。CPUの再帰MAは別の144ケースで真のPとWB全制約に一致。係数再帰はCPU参照であり、可逆FMA全体の実測ではない。
- 次の判定: 69点を毎回即時正規化する構成は避ける。ゲージをブロックで遅延して、必要なピボットだけ射影評価する可逆二分再帰を構築。その後にP/Bと公開マスクの位相作用、同一hash公式両saltの検証。有限体積のCPU件数や入力線のみの0 paidは復号器の費用ではない。

## 論文・既存記録・公式

- [Tang・Hanの原著](https://arxiv.org/abs/2207.11079): GF(4096)・(4096,3584)の512冗長点における古典計算での10倍。今回の70点・可逆CCX費用へ換算しない。
- [#303](https://github.com/corcondor/gvqcc/pull/303): 係数空間のadaptive packed half-GCD / Padé。900Qの既存70語抽出はNative 102,180 paidだが、今回の線形座標変換・初回ピボットと入出力契約が違う。直接差し引けない。
- [#671](https://github.com/corcondor/gvqcc/pull/671): P,Nを所与とする位相作用の実KMB。既知のstress誤りを受け継ぐため、後段候補の参照であり採用済み接続ではない。
- [Kaggle公式評価](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/overview/evaluation)、[公開DQIノート](https://www.kaggle.com/code/hengck23/dqi-kmb-at-59-56854)、[Qualtran KMB仕様](https://github.com/quantumlib/Qualtran/blob/main/docs/kickmix/kickmix_binary_format.md)。ノートの単独値を同等スコアやこのKMBの測定値として使用していない。

## 再現

Python 3.12, `pip install kickmix==1.0.0 numpy`。パッケージに含まれるバインディングの自己申告バージョンは0.1（原票のモジュールSHA参照）。

```sh
python wb70.py
python native_replay.py
python gauge.py
zstd -t artifacts/*.kmb.zst
for f in artifacts/*.kmb.zst; do zstd -dc "$f" | sha256sum; done
```

直リンク可能な圧縮KMB本体、非圧縮SHA-256、生成器、Native原票はこのディレクトリ。