# q548 exact local zero flag: counterexamples and sparse 28-bit research guard

Base adopted Gray128-Reciprocal raw SHA256 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0, 900Q, 317994 static paid, 437614889 ops.

## q548 admission fails

Exact physical flag generation at [420507274,420507309): 11 CCX in an AND chain, inputs q501,298,29,633,422,50,207,865,744,152,175,636. All eleven scratch targets last written by HMR in the same active outer scope 692730. The measured flag is a local 12-bit word zero test, not a global syndrome-zero predicate. The flag holds after X at 420682099 until HMR at 422116711. Its measurement has an original conditional quadratic repayment; additional phase defects occur later. Merely applying a Z while this flag is live cannot implement the complete zero-shadow repayment.

Whole-adopted-tape independent C++ trace: ordinary512, batch165 512, dense144 confirm prior observation; zero144 q548=1 on 128 active lanes (16 inactive scope). New 1815 legal synthetic inputs, including independent sparse weights, structured zero prefixes and equal-amplitude multiplicative cosets: 33 false positives, all correctly restored and with correct original phase. Specifically 32 weight21 cosets and one independently generated weight33 input. This refutes universal global-zero reuse, even restricted to originally successful inputs. Explicit counterexample error vectors and seeds in reproduction archive. All 36 CCX controlled directly by q548 audited using two conservative affine relation spaces under flag 0/1: no linear replacement proved. Full-wire trace on first 512 structured cases, candidate lifetime >=1000 instructions after the gauge seam, identified only three q548 intervals. Not a proof no other useful predicates exist.

## Separate fallback: exact sparse recurrence + fresh Toeplitz28

Do not use q548 as a global flag. Rewrite only final #379 suffix at 595013270; parent raw 336486688663ceff132fa1bf36baa331dd8ceceecf757170d9421c092f6fabfd. Exact descending recurrence over GF4096 modulus0x1053: S_j ^= 1301*S_(j-1)+2602*S_(j-2), j=69..2. Keep first two words (24 bits) unchanged. Inverse applies shears in reverse order. 840 binary basis tests and 24 pure ghost basis tests all pass. Chart 9951->8228 CX/direction. Fresh independent systematic Toeplitz28 and exact AND/HMR. Pure quadratic ghost detected deterministically; for any fixed nonzero restored output, conditional collision <=2^-28 with independent fresh uniform coins. Bound is weaker than #379's 2^-32 by factor16; union bound for 102400 fixed-input tests 0.0003814697265625. No measurement postselection. This is a research cost/confidence tradeoff, not equivalent to the old randomized predicate for every coin history.

Complete 900Q KMB 317988->317984 static paid, 595087653->595077943 ops. Raw SHA256 a18865bc71893c38573ff2e138853f5a9a5b9cb5089651fad5cd702eccf6c4bf, zstd SHA256 baa148e25a7cc0baf1e910190bcfb3ed6e4c6c6aad2965f077a4cf2d228108e3. No changes to core/gauge/observer/shadow prefix. Matched C++:
| panel | n | #379 paid | new paid | union |
|---|---:|---:|---:|---:|
| ordinary |512|161844735|161843679|0|
| batch165 |512|161863238|161862222|0|
| dense |144|45520237|45519949|68|
| zero |144|40460040|40459768|0|
All final syndrome and phase outputs match #379 on these 1312 cases; dirty and public mask zero errors. Total -2632 executed paid. Ordinary mean 316102.998046875->316100.935546875. Full KickMix1.0.0 with 50 balanced chunks, 32 matched zero/ordinary/batch165 shots: all clean, paid 10118562->10118494. New normal mean still +11.7734375 vs adopted 316089.162109375. No official102400/score claim; no complete zero error repair; do not merge/submit. The fallback does not use q548, and no q548-induced paid reduction has been demonstrated.

Strict Lean local Boolean/recurrence identities 9 declarations registered, not whole KMB or statistical proof. All source and receipts in separate archive. Preserve original candidate.