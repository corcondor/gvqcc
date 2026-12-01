# 894Q retained coset/Frobenius fixed-profile research

Exact parents: GVQCC_GF64_Coset_Frobenius_894Q_FULL_RESEARCH.zip. Reuses the existing retained inverse idea in base/parent/retained_inverse.py and applies it throughout all four five-stage physical tapes. No claim of a new inverse formula. No official submission.

Retain 18 tower-field dependency wires through the cache lifetime rather than computing the tower intermediates twice. Retire the reciprocal and then the intermediate registers in reverse dependency order with HMR and phase corrections. The isolated 42-wire cache changes 102→66 CCX and 48→30 HMR. Exhaustive 4096-field-element check, all 30 independent outcome phase coefficients zero on all inputs. Whole 894Q tapes on paired dense masks:

| Profile | parent paid | new paid | delta | new ops | cache lifetimes |
|---|---:|---:|---:|---:|---:|
|34|254949|248613|6336|13111704|176|
|33|259473|252993|6480|13204102|180|
|30|275133|268221|6912|13628598|192|
|26|306753|299265|7488|14652562|208|

For each pair, 512 inputs x 2 independent HMR histories, all five error counters zero. Profile 34 also passed paired uniform mask 1024 checks (254943.386719→248607.386719) and mixed mask 2048 checks (248803.458984→242467.458984). These are fixed-profile whole tapes, not general DQI or official distribution. All scan operands retained; exact parent SHA-256 and 45 operand streams verified for each splice. Reproduction requires the original research archive, not the unavailable Kaggle ZIP. Lean proves local Boolean repayment and resource accounting, not whole circuit correctness.