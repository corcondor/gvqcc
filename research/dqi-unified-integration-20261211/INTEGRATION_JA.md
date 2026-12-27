# DQI統合実装の共通台帳 — 2026-12-11 / RESEARCH ONLY / NOT ADOPTED

第一段階: 889Q以下、両公式salt各102400ショット、各平均paid<315000、全誤り0。後続285k。今回の実装はpost-locator段階だけであり、この全回路条件を満たしていない。競技提出、採用、main merge禁止。

## 物理実装済み: #672 + #394/#676
#672 commit 6483963a8f3d709504de4e7828683c8d4bdddaf8 を固定。
solve.py::emit の inverse scratch (work[1:3]の21線) と scale temp (work[4],12線) は異なるmacro内にあり、逆元macroが全測定位相補償を終えた後で scale tempをwork[1]へ配置。900→888Q。840データ線、q840..851 reciprocal、q852..875 inverse scratch（21使用）、q876..887 gauge。scale temp=q852..863。既存CCX数は不変。q840..850を位相走査のroot flagにも時分割する。
weighted888.py は #394/#676 と同じ三角せん断の数学を packed_return.Tape.toeplitz で実装、6174 paid/way。Pと保持35症候から weighted Nを生成し、#672位相処理へ直列接続し、逆せん断で戻す。公開マスクCZを各点x^-1の双対へ変換。量子データの外部復号は行わないが、入力P自体は supplied locator。70 raw-Sではない。
新規 weighted888.kmb: SHA 64775ce13d91a24e6360d4747856cf5045ad51e6e53bcc053a650617c05c75f6、888Q、61620bits、31110911 ops、298473 paid。旧#676 f8167c30dcdef695fc5afc59f6d2083a3ad9ea43b7cfe158f3b0ce155c8ab905 の同一固定プロファイル 128 Native試験0、今回も128 Native試験0。新しいbroad 256試験66 union、32 phase、2 workspace、66 restore、0 public mask。別broad fixtureなので旧版との同一入力比較とはしない。単独固定プロファイルP,N位相段階 b8f306b0a90b455d234b667e0f4d4bac058a67eb27d173c1c8977b1fc604d8c3、888Q、286125 paid、128 Native固定入力0誤り。

## 物理実装済み: 特異次数の別スケジュール
gapped888.py は #672 Deferred.construct のprofileを切り替えて独立KMBを生成。#661/#676の反例 X^35+1 とそのMobius変換を使用。#335の動的非単位GCD solverを物理統合したとは主張しない。
[0]: 888Q 72357 paid 24213675 ops 128 Native error0、SHA 8c947131d8c95a5c3e7ad6ac1a25b0de9b2dce1220b1572e1356045b68916e66。
[16,2,0]: 888Q 115605 paid 25560875 ops 128 Native error0、SHA b5da0be0cee993016707f892d33a54c94282a81f4de4bf5cbdfa3579a1e1a0ba。
各別の入力契約。実行時のcoherent profile選択、一般次数、raw-S入力は未実装。平均paidとして加重平均してはならない。

## 未統合の実コードと次の条件
- #303 balanced_pade_reference.py::extract はCPU参照であり、出力をhostから渡さずraw Sを可逆に上書きする入口が必要。#676のP+35 momentsは逆向きの70症候回復まで証明してから接続。
- #335 residue_gcd.py::program(ds)/lower/build と general_return.py::T.rational は固定ds。非単位GCD残差rho、次数落ち、同じpivot履歴を#672 Deferred._projectiveへ移す。今回のgapped scheduleは入口の一部の実験だけ。
- #669 fused.py::BlockGauge.terminal2 は評価点2x2のphase-only contractで、#671 Direct.solve_eval の二RHS変換とは異なる。行列式/余因子の演算順を共通ABIへ移す必要。#671 fused_back.py はstress 13件差のため採用しない。
- #671 direct_dual_convolution.py::dual_cross/joint/direct_transform は評価基底から双対へ戻す演算。#672 odd_return.py::couple は別の係数配置。rank-threeの4積→3積を適用できる同じクロス積だけを同定する。重複追加禁止。
- #308, #438, #444 make_direct.py は位相専用/根の留数座標。#444は二次因子(b,c,h0,h1)を入力にする。未生成の因子やmask-dual係数を外部供給しない。
- 900Q full_residue_phase.py は基底同値変換でpaid不変。後付け不要。
- #213の転置三角積と#394の実装は#676で既に接続済みで、二重課金しない。
- #665 splice.py のfront/backオフセットは特定の900Q親限定。一般化には固定親SHAと実物seamの同一性を確認。短縮61c77130未回収の状態では全統合成功と言わない。
- 全体315k予算から298473を引くと厳密に16527未満のpaidしかraw-S往復に残らない（他の追加費用を無視した上限）。#671 190871 stageは別幅/別ABI/異常入力未修復なので単純差引不可。次の主対象はraw-S抽出と可変次数の一体化。採用には全幅、Native同一入力/seed、既知反例・全重み・公式両salt、Lean確認とKMB本体の保存が必要。

## 再現
reproduce.sh と weighted888.py、gapped888.py、原票を収録。CPython 3.13 / NumPy / KickMix 1.0.0 / g++ C++17。
Vercel sandbox dqi-complete-first-20261211、snapshot snap_LDghAvmzf0TX1PwssC8p8fGIU39j （7日期限）から再開確認済。/tmp/gvqcc-integrated-1211/half に生成済KMB/zstと原票。KMB_SHA256SUMSで照合。GitHubへ実KMBは未掲載。SOURCE_SHA256SUMSは実生成時のソース。fresh reproduce.sh一括再実行は未実施。Lean/公式評価0件。元のSyed Asad AliほかのApache-2.0 LICENSE/NOTICE、#394/#655/#672/#676 attributionを維持する。研究用、未採用。
