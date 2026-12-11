# InvSqrt：競技用36Qでの時間横断位相選択

親は Syed Asad Ali の `f5d4cad34d4d5fa93f8950db8916ee9bc532087689bb0e210f58eef0a6c012e4`。親KMBは再配布しない。研究記録であり、競技版・提出物は更新していない。

## 回転を置く位置だけで解決できる範囲

残り31角を固定し、削除した二角以外の回路位相から目標位相までの差を r(x)、許容誤差を t(x)、要求する最小余裕を M とする。置換角が x で必要とする区間は I_x = [r(x)−t(x)+M, r(x)+t(x)−M]。0 が I_x に入らない x は必ず選択ビットが1になり、置換角は全該当区間の共通部分 I に入る必要がある。I と I_x が交わらない x は逆に必ず0になる。二進選択自体は各 x で自由としているため、I が空ならどんな判定関数でも失敗する。

- **全528組を比較**。区間が空でない組は、追加paidゼロで勝つ位相余裕（18,872,157 ticks ≈ 1.02306e−12 周）でも、わずか1 tickの正の余裕でも、最小二角だけだった。他の527組には、共通部分を空にする具体的な入力対を記録した。
- **最小二角でも、同じ時点の任意のアフィン式では不可**。古典ガード外の31,976切断点で36本全部を使えるGF(2)線形系を解いた。競技費用の閾値で候補0、余裕ゼロでも全強制行で候補0。全測定0の系列で得た反証であり、その系列を含めて正しく動く方式を対象とする。
- **別時点まで広げても、既存線を4本以下XORする方式は不可**。既存のどの時点から取ってもよく、補数も許し、保存コストも無料とした緩和。768件の強制入力上で、3本までを元の署名で直接検査。4本までの試験では64ビット線形写像を用い、余裕ゼロで約1,416万組の二項XORに対して二組を足す一致は0だった。余裕ゼロでも不可能なら、正の余裕でも不可能。競技費用閾値での64ビット射影に偽候補があることも原票に残した。AND、5本以上の時間横断XOR、31角の同時再最適化は対象外。
- 追加観察：元の33制御列と定数列は標本上で素数法ランク34。定数位相を既存の角度の変更だけに全域で正確に吸収することはできない。最小8角を1角ずつ独立に別位置へ置き換えても、残り32角固定では元の絶対余裕を超えなかった（テスト対象は `margin_gain.json`）。

## 実KMBとpaid

無条件1,260箇所と条件付き467箇所で、論理積を既存線のアフィン式に置換できるか調べた。無条件の候補は0。条件付きで見つかった13箇所は全域・3測定系列で一度も実行されなかった。その13命令を除いた実KMBは `5fae3efdf00a0d3061a4c5532e6c9e4771dc6ae5033da6ef0c67e554a9cee677`。独立全入力×2測定系列で親子の位相差0、復元誤り0、同じ測定系列で実行paid同値。公式Verifierも共通seed 10173の全入力各1ショットで、平均1,432.751906 paid、合成込み費用60,109.846308が親子で一致。公開公式Verifierの両salt、全3,133,452入力×各1ショットでPASS（測定seedがKMBハッシュで変わるため、この結果の僅差を費用改善としない）。実行paidと競技スコアの更新は未達。親由来のKMBをそのまま添付せず、固定SHAから再生成できるコードを掲載した。

同じターゲットの複数CCXを二次形式のランクでまとめる探索、既存ANDの逆計算を測定消去に変える探索（18対）にも、有効な候補はなかった。

## 再現

KickMix 1.0.0、Python、NumPy。保存したJSONの `line` はKickMix出力の0始まり。JSONの `*_matched_1` は親子の測定seedを揃えた比較であり、公式saltによる試験とは別。
```sh
mkdir -p out
python pair_budget.py parent.kmb --out out/pair_budget.json
python selector_bound.py parent.kmb --out out/selectors.json
python cross_time.py parent.kmb --out out/cross_time.json
python four_signals.py parent.kmb --out out/four_signals.json
python offset_check.py parent.kmb --out out/offset_check.json
python margin_gain.py parent.kmb --out out/margin_gain.json
python elide.py parent.kmb --out out
python guarded.py parent.kmb --out out
python factor_windows.py parent.kmb --out out
python fresh_erase.py parent.kmb --out out
```
Verifier: [固定ソース](https://github.com/Inzainos/quantum-circuit-compilation/blob/4277c767440df9efb8a90860ae2ce47028e46ba9/verifiers/invsqrt/verify_submission_invsqrt.py)、SHA-256 `ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a`、`--batch-size 2044`。1ショットの設定は `--shots-per-x 1`。GitHubへの記録のみ、main/Kaggle未変更。
