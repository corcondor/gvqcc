# b1403: 固定算術の S/T 位相修復を mod 8 で除外

旧版だけでなく、[60,006.31 の joint14.kmb](https://github.com/corcondor/gvqcc/blob/66f419dd2e12d405a585dfdc520ec4f457f81d07/research/invsqrt36-guarded-recovery-20261212/joint14.kmb) にも同じ証明が通る。両回路を同じ1,080合法入力・物理測定全0で再生した。非定数16方向、標的の真33入力、すべての評価列が一致。宣言を除く0始まりで、joint14 の測定命令は13455、修復後に観測する254切断は13473〜13726。

8分の1回転を単位とする。ライブ線の任意アフィンパリティへの S/T に加え、独立なデータ積 g=A·B を高々1個だけ導入してよい。新しい積を既存算術に戻さない読み取り専用モデルで、Z/CZ/CCZも許す。パリティを整数展開する定数・一次項の係数は任意、二次は偶数、三次は4の倍数。L XOR g = L + g − 2Lg を使うと、許可する位相の係数空間は「次数0〜2は任意、次数3は2の倍数、次数4は4の倍数」に含まれる。無料グローバル位相および時点をまたぐ全列を含めた緩和である。

| 検査 | 結果 |
|---|---:|
| 重み付き列 | 2,517 |
| 双対との内積が mod 8 で非零の列 | 0 |
| 目的の位相 4f と双対の内積 | 4 |

よって、この固定算術・有限観測区間での修復は不可能。2つ以上の新しいデータ積、既存データゲートへの入力、測定位相の変更、任意角、上流区間の再合成は除外しない。費用更新や新KMBを主張する結果ではない。

再現: [combined36.kmb](https://github.com/corcondor/gvqcc/blob/f1fa33d23587fe35d98951581bd8597d27e4c741/research/invsqrt36-hyperplane-carry-20261212/combined36.kmb)、上記 joint14.kmb と [witness.json](https://github.com/corcondor/gvqcc/blob/906fbcea6328e7d40efa52ba8f8bf4f875655f0f/research/invsqrt-reverse-phase-dp-20261212/sign_certificate/witness.json) を保存し、`node verify_mod8.mjs combined36.kmb joint14.kmb witness.json`。標準 Node.js のみ。原回路制作者 Syed Asad Ali、[NOTICE](../NOTICE)。
