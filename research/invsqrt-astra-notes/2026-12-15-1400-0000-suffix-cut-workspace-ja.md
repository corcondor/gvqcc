# 逆平方根36Q：末尾シフトと b2417 の共同再合成

2026-12-15 JST。比較親 e7a53210。命令番号 L は KMX の1始まりの表示行（レジスタ宣言を含む）であり、命令インデックスとは区別する。

## 1. 発見状況

- **確定した比較親**：36Q・33一般角回転・平均T 5・期待1,400.000 paid・期待費用58,935.268456。公式検証器の default/notebook、各200,540,928ショットでPASS。Kaggle未提出。
- **発見したもの**：偶数レーンの14積を、同じ14積の別の計算に組み替える候補。元の10本の出力をすべて保ち、最後の積の値を追加で取り出せる。奇数レーンは変更しない。係数行列と独立再計算で算術を確認。
- **未確定**：この14積を36本の実線へ割り付けたKMX/KMB、および全測定履歴の位相補正。期待paid・費用の削減は未達。追加積ゼロで出力・消去・位相補正が収まれば、末尾 b2417=1 枝の3 paidを2にでき、期待 −0.500 paid / −18.00（1,399.500 / 58,917.268456）が目安。追加費用が発生すればその分を差し引く。

## 2. 対象命令と境界

- KMX L20332–L21094 が監査範囲。付録Aには対象の28積と測定・最終補正を抜粋する。入力の偶数／奇数レーンへの対応は L20369 の状態。偶数入力 x₀,x₂,…,x₁₈ は (q22,q0,q4,q2,q6,q10,q12,q26,q16,q21)、奇数入力 x₁,x₃,…,x₁₉ は (q32,q3,q19,q11,q5,q33,q20,q35,q34,q18)。
- 偶数レーンの既存14積：L20532, 20543, 20547, 20557, 20567, 20573, 20579, 20617, 20619, 20623, 20625, 20630, 20632, 20639。最後の7積は L20617–L20639。奇数レーン14積の行も付録Bに列挙。候補の抽象置換列には、物理CNOTや論理線の割り付けは含めていない。
- L20933: HMR q17 b2410。L21028: HMR q28 b2417。L21029–L21059: b2417=1 枝。L21032/L21037 にCCX、L21041 にCCZ。L21060–L21068: b2417=0 枝。L21064 に b2410 条件のCCZ。両枝をまとめて費用と位相を比較する。

## 3. 何を一致させるか

- s=10−⌊log₄(x)⌋、Pᵢ=[s≥i]。候補JSONの入力 x₂ⱼ と、下の位相式で読むシフト後の x₂ⱼ を区別する。以下、後者は x̃ と表記する。
- A=¬x̃₁₈·¬x̃₁₉、観測ガード G=A·¬x̃₁₇。このガード上だけ旧Wと同じ値を要求する。G=0 の点で旧Wのデータ値を復元する条件は課さない。ただし、余分な値のHMRが作る位相は別途全履歴で精算する。
- 見つかった代表は W′=P₁·x̃₁₆ ⊕ [s=1]·(x̃₁₀⊕x̃₆⊕x̃₂)。b2417 の観測ガードでの一致が探索の条件。元の10本の算術出力の一致は全スケールで要求する。
- b2417=1 の補正の候補式は A(P₁⊕W′)¬x̃₁₇ ⊕ b2410·A·P₁。b2417=0 の旧符号は b2410·P₂。元の算術出力を保つだけでは、これらの符号条件を満たしたことにならない。
- W′ のHMR結果を m とすると、P₁で直接払える二次項を除いて m·P₂·(x̃₁₀⊕x̃₆⊕x̃₂) が残る。L20933より前の q17=P₂⊕P₁₀ が候補線で、P₁₀ 上ではXOR因子が0。しかし、W′を書き込んだ線を測定した後に同じW′をデータとして読めない。先に読み出す・別の時刻で精算するなど、因果順を守って解く必要がある。
- 採用条件：36Qを維持し、全3,133,452合法入力で出力・回転・作業線復元を一致させ、全形式HMR履歴で符号一致。補正は確定済みの古典結果と、その時点で生存している線のみ。期待paid・公式費用とも比較親より厳密に小さく、両salt×64でPASS。

## 4. 何を探索したか

- 旧中間基底の31部分空間では、W側を緩めても元の出力が最低1方向欠けた。旧7積を単に並べ替える問題としては解決していない。
- s=1 層の10係数を固定せず、24通りの初期基底から、s≥2の投影で区別される72クラスを作った。第8クラスで、付録Bの14積が算術条件を通過。
- 多スケールの階数不等式：任意のスケール集合S上で連結した変換差分の階数は、その集合で変化するランク1更新のガード数以下。参照スケールの片側の積を固定して望遠差を取ると、各更新が全差分で共通の一方向しか追加しないため。先頭クラスで6ガードの100,947多重集合 → ペア判定64 → 3スケール判定43。これは棄却数で、時間短縮やpaid削減の実測値ではない。
- 独立確認：付録Bのマスクを使い、11スケール×10単位入力で旧出力10本と候補出力10本の不一致0。追加出力についても、**シフト後**の x̃ を使用して W′ の上式を照合し、不一致0。各スケールでGF(2)線型なのでこの算術モデルの全入力に拡張できるが、物理配線、到達条件付き位相、HMR履歴までの等価性の代用ではない。

## 5. 切断ごとの作業線と因果条件

| 切断・命令 | ここで保持／消去する値 | 判定 |
|---|---|---|
| L20369（算術入口） | 偶数・奇数の各10本とスケール制御。入口の軸は上記の順序 | 旧回路を基準 |
| L20532–L20639（偶数側の置換対象） | 元の偶数出力10本＋候補の W′=Z₁₃。同区間に挟まる奇数側は保持 | 11スケールの係数一致。物理線は未割付 |
| L20664–L20686（奇数側の終盤） | 親では奇数側最後の7積。偶数側の追加値との同時生存を検査する | 奇数側の変更は候補に含まない |
| L20933 直前 | q17 は P₂⊕P₁₀。補正に必要な低位XORは P₁₀=1 で消える | q17 を利用できるのはHMR以前。補正係数 m が未確定なら使えない |
| L20933 | HMR q17 b2410。この命令より後でのみ b2410 を補正に使える | 旧回路で確定 |
| L21028 | HMR q28 b2417。ここを越えるまで b2417 は未知 | 旧回路で確定 |
| L21029–L21059（b2417=1） | 親は q8、q9 を作業線に使い、q13 とCCZ。q8は L21043、q9は L21051 でHMR。分岐内で無料補正 | q8・q9 の使用を変える場合、測定符号も再導出 |
| L21060–L21068（b2417=0） | L21064 は CCZ q18 q21 q13 if b2410 | 元の位相を維持するか、等価な補正に置換 |
| 終端 L21094 | データ復元、全作業線復元、位相・回転を比較 | 候補KMBができてから検証 |

W′を消去する独立コイン m は候補の論理名であり、物理ビット番号ではない。候補の切断階数ピーク15は、偶数レーンモデル内の中間値の指標に過ぎず、36Qに収まる証拠ではない。W′を作る・最後まで読む・m を得る・補正に使う線が消える、の順序を確認する。同時生存が足りなければ、異時刻の無料CZに分けるか測定・読み出し順を組み替える。既存HMRの結果を同一のコインとは扱わない。

## 付録A：対象積と最終補正（親の実命令から抜粋）

```text
L20532 CSWAP q23 q4 q6
L20537 CSWAP q23 q19 q5
L20543 CSWAP q23 q2 q10
L20544 CSWAP q23 q11 q33
L20547 CSWAP q23 q4 q2
L20552 CSWAP q23 q19 q11
L20557 CSWAP q23 q6 q10
L20558 CSWAP q23 q5 q33
L20567 CSWAP q23 q0 q15
L20573 CSWAP q23 q15 q22
L20579 CSWAP q23 q0 q22
L20590 CSWAP q23 q3 q15
L20596 CSWAP q23 q15 q32
L20602 CSWAP q23 q3 q32
L20617 CSWAP q23 q16 q21
L20619 CSWAP q23 q12 q16
L20623 CSWAP q23 q15 q21
L20625 CSWAP q23 q15 q26
L20630 CSWAP q23 q12 q15
L20632 CSWAP q23 q16 q26
L20639 CCX q23 q6 q7
L20664 CSWAP q23 q18 q34
L20667 CSWAP q23 q15 q18
L20669 CSWAP q23 q15 q35
L20672 CSWAP q23 q20 q34
L20677 CSWAP q23 q15 q20
L20679 CSWAP q23 q34 q35
L20686 CCX q23 q5 q14
L20933 HMR q17 b2410
L20936 CCZ q3 q0 q9 if b2410
L21028 HMR q28 b2417
L21029 PUSH_CONDITION if b2417
L21030 X q34
L21031 X q16
L21032 CCX q34 q16 q8
L21033 X q16
L21034 X q34
L21035 X q18
L21036 X q21
L21037 CCX q18 q21 q9
L21038 X q21
L21039 X q18
L21040 X q8 if b2410
L21041 CCZ q8 q9 q13
L21042 X q8 if b2410
L21043 HMR q8 b2437
L21044 PUSH_CONDITION if b2437
L21045 X q34
L21046 X q16
L21047 CZ q34 q16
L21048 X q16
L21049 X q34
L21050 POP_CONDITION
L21051 HMR q9 b2447
L21052 PUSH_CONDITION if b2447
L21053 X q18
L21054 X q21
L21055 CZ q18 q21
L21056 X q21
L21057 X q18
L21058 POP_CONDITION
L21059 POP_CONDITION
L21060 BIT_INVERT b2417
L21061 PUSH_CONDITION if b2417
L21062 X q18
L21063 X q21
L21064 CCZ q18 q21 q13 if b2410
L21065 X q21
L21066 X q18
L21067 POP_CONDITION
L21068 BIT_INVERT b2417
```

## 付録B：候補の14積・出力マスク（抽象命令、物理KMX未確定）
```json
{
  "parent": "e7a5321047da7dfc655d6cd6c81c8376dfd01146e95a9d185191ee6a34c96edb",
  "scope": "arithmetic synthesis only. No physical scheduling, measured-phase proof, KMB or verified savings yet.",
  "source": "e7a5.kmx; L20332..L21094 exact 1-based incl register declarations",
  "inputEven": [
    22,
    0,
    4,
    2,
    6,
    10,
    12,
    26,
    16,
    21
  ],
  "inputOdd": [
    32,
    3,
    19,
    11,
    5,
    33,
    20,
    35,
    34,
    18
  ],
  "inputAt": 20369,
  "rule": "s=10-floor(log4 x); X_j=x_(2j) for even lane, j=0..9. At s=0 Y=X; for s>=1 Y_i=[i>=s]X_(i-s) xor b_i X_(10-s); b=397. Zi=[F_i>>s &1] AND parity(inputMask_i . [Y0..Y9,Z0..Z(i-1)]). Output parity(outputMask . [Y0..Y9,Z0..Z13]). Least significant mask bit = Y0. W'=Z13. All 55 graded linear coefficients match including leading bit. Odd lane unchanged.",
  "priorEvenOp": [
    20532,
    20543,
    20547,
    20557,
    20567,
    20573,
    20579,
    20617,
    20619,
    20623,
    20625,
    20630,
    20632,
    20639
  ],
  "priorOddOp": [
    20537,
    20544,
    20552,
    20558,
    20590,
    20596,
    20602,
    20664,
    20667,
    20669,
    20672,
    20677,
    20679,
    20686
  ],
  "priorGate": [
    [
      1638,
      341
    ],
    [
      1228,
      682
    ],
    [
      682,
      3891
    ],
    [
      682,
      3276
    ],
    [
      1444,
      438
    ],
    [
      1170,
      17261
    ],
    [
      310,
      49883
    ],
    [
      1872,
      396
    ],
    [
      924,
      131237
    ],
    [
      1290,
      131864
    ],
    [
      454,
      524882
    ],
    [
      602,
      1835569
    ],
    [
      1686,
      1441990
    ],
    [
      972,
      3106304
    ]
  ],
  "priorOut": [
    15263745,
    6525954,
    11776004,
    16095240,
    9921552,
    13428768,
    11768896,
    16101504,
    8362240,
    11494912
  ],
  "pureBasis": [
    682,
    1228,
    240,
    1792,
    160,
    1122,
    192,
    8
  ],
  "candidateGate": [
    [
      682,
      409
    ],
    [
      682,
      614
    ],
    [
      1228,
      3752
    ],
    [
      1638,
      3413
    ],
    [
      422,
      731
    ],
    [
      1020,
      11520
    ],
    [
      1170,
      16822
    ],
    [
      1332,
      82797
    ],
    [
      1990,
      79774
    ],
    [
      1290,
      196033
    ],
    [
      1020,
      803584
    ],
    [
      602,
      1281164
    ],
    [
      1686,
      1899897
    ],
    [
      6,
      3905264
    ]
  ],
  "candidateOutput": [
    5178369,
    16057346,
    6970372,
    3922952,
    13601808,
    15331360,
    6976576,
    3917952,
    8432896,
    1895936,
    8388608
  ],
  "candidateZ_55bits": [
    "198003300600c0",
    "66600cc0198306",
    "aaaa0002a80",
    "2ab550000ad403",
    "6dbb60001b0370",
    "155fa010568",
    "36c0000b600181",
    "16d00db68029",
    "3c118000004618",
    "64e00b20000019",
    "16e52e0736ce",
    "1e0063bc07804",
    "3797400ee00107",
    "25500000000000"
  ],
  "bridge": "W'=P1*x16 XOR [s=1]*(x10 XOR x6 XOR x2); P_i=[s>=i]. W' under A*!x17, A=!x18*!x19 agrees with P1*x16. b2417 sign on L21028..21059 equals A(P1 XOR W')(!x17) + b2410 A P1 (XOR conventions). b2417=0 L21060..21068 is b2410 P2; b2410 written L20933. W' HMR(m) leaves extra P2*(x10 XOR x6 XOR x2) when m=1 modulo CZ with P1. q17=P2 XOR P10 until L20933; lower factor vanishes for P10. Timing OPEN; phase and workspace costs require validation.",
  "candidatePeakBoundaryRank": 15,
  "scaleMasks": [
    1,
    1,
    2,
    3,
    75,
    78,
    36,
    111,
    250,
    25,
    78,
    5,
    7,
    178
  ],
  "priorOddSequenceNote": "priorGate, priorOut are for even lane only. The odd lane has a different physical order for the final transpositions; see 付録Aの親命令抜粋."
}

```

## 付録C：独立係数再計算
```python
import json
# Run from a directory containing the JSON in Appendix B as W245_candidate.json.
d = json.load(open("W245_candidate.json", encoding="utf-8"))
def run(s,j,g,out):
    x=[int(k==j) for k in range(10)]
    y=x if s==0 else [(x[i-s] if i>=s else 0)^(((397>>i)&1)*x[10-s]) for i in range(10)]
    u=sum(v<<i for i,v in enumerate(y))
    for i,(f,a) in enumerate(g):
        assert a < (1<<(10+i))
        u |= (((f>>s)&1)*((u&a).bit_count()%2))<<(10+i)
    return [(u&a).bit_count()%2 for a in out]
for s in range(11):
    for j in range(10):
        old=run(s,j,d["priorGate"],d["priorOut"])
        new=run(s,j,d["candidateGate"],d["candidateOutput"])
        assert old==new[:10], (s,j)
        assert new[10]==((int(s>=1)*old[8])^(int(s==1)*(old[5]^old[3]^old[1]))), (s,j)
print("110 basis cases: 10 data outputs and W' agree")
```
