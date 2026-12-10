# def25a7d: 889Q full-tape measurement uncompute and affine transport (NOT ADOPTED)

Parent raw SHA256 4e7b92e7e19cd8d2c64481462dbfd917a857f0d02f13955b32ecd7f9b0dc6831. Candidate raw SHA256 def25a7d4151738846b8aeacdb1adc38e45a93cc7567f29286af9a3f62f058cd. Parent 183349037 instructions, candidate 183349190; 889Q, 268781 classical bits, raw size 1580483179 bytes. 77 fewer static paid gates. Candidate zstd SHA256 3eed22345a69fd7c0b1eec15161a09580e89a772ecce305eec1220db47722b6c, 210974271 bytes. Delivered complete candidate + source + input panels + receipt archive GVQCC_889Q_def25a7d_FULL_transport_rebuild_tests_NOT_ADOPTED.zip, 212592361 bytes, SHA256 a0ab4b536bd34b28a6bf231cb1b46c2143d948269110add352fba5e8a0244fb7. Streamed decompression hash and ZIP CRC checked. Binary is in the delivered archive, not hosted on GitHub.

## Measured results (independent C++ full tape replay, NOT Native or official)

|panel|shots|parent paid total|candidate paid total|inherited phase errors|new output/phase differences|
|---|---:|---:|---:|---:|---:|
|natural seed 202612110521, measurement 17|64|17481926|17481550|4|0|
|natural seed 202612110522, measurement 118|64|17482244|17481868|7|0|
|balanced 0..35 seed 202612110523, measurement 219|64|18783272|18783000|4|0|
|weight35 seed 202612110524, measurement 20261211|64|19108019|19107773|4|0|
|total|256|72855461|72854191|19|0|

Natural mean 273157.578125 -> 273151.703125. Mixed mean 284591.64453125 -> 284586.68359375. 1053 executed product uncompute retirements, 217 executed affine transport retirements. 77 edit-boundary state checks per panel, all match; final syndrome, workspace, mask, private bits and raw phase differences zero. Original measurements coupled by original PC, added HMR words independent. Not matched stock Native RNG order. Inherited errors not fixed. Official 0 shots, Native 0 shots, Lean not executed (Python 3.13 runtime lacks compatible installed KickMix; available wheel targets 3.12). NOT ADOPTED, no submission.

## Rebuild specification

Parent recovery: ../889q-recovery-ledger-20261211/4e7b92e7.md. Verify parent SHA first. At each of the following 76 zero-based ORIGINAL PCs, replace original CCX(a,b,t) by HMR(t,268780), CZ_IF(a,b,268780), BIT_STORE0(268780), preserving other operations. Symbolic tracking proved t=a*b in the active scope; replay separately checked this identity on all active test lanes. HMR phase and conditional CZ cancel for each outcome, reset private bit. Increase classical width by 1.

PCs:
114583842,114586199,114586255,114587146,114599502,114599558,114601444,114603388,114605332,114607276,114609220,114611164,114631725,114631812,115162401,115162468,115162499,115828140,115828585,115828652,115828750,116467560,116468005,116468072,116468103,116468170,116468228,116468439,116468566,116468624,117040705,117040736,117596359,117596804,117596871,117596902,117596969,117597027,117597238,117597365,117597423,118096135,118096202,118096233,118096300,118554675,118554742,118554773,118554840,182341246,182341247,182341248,182341250,182341251,182341252,182341253,182341254,182341255,182341804,182342416,182425935,182425936,182425937,182425938,182425940,182425941,182425942,182425943,182425944,183074021,183074022,183074023,183074024,183074025,183156932,183157544.

Affine transport: delete original PC 167179027, replace original PC 167179113 by CX(357,775); CCX(570,431,357); CX(357,775). The propagated quadratic delta has exactly the required support; control values unchanged. Preserve all other original instructions and register metadata. Adjust KMB operand-plane headers accordingly. The delivered ZIP contains symbolic_scope.cpp, transport.cpp, patch.cpp, replay.cpp, native.hpp, stream.hpp, panel.py, both edit lists, binary, all four packed inputs and receipt.json. The additional symbolic_transport.cpp experiment found three more possible affine-donor sites (not incorporated into this binary or replayed). Do not report them as verified improvements.

Reference: https://github.com/corcondor/gvqcc/blob/488d756ec782ba5074c08a4d24abee34edb92b9b/research/dqi900-paid-reduction-20261210/MEASUREMENT_TRANSFER.md . The 900Q transport is not ported by literal wire substitution; its conservation conditions were generalized into exact-state measurement-uncompute and affine propagation proofs. This is a new physical full KMB, but not a repair of the short decoder. Further work should address inherited phase faults rather than treating this small savings as completion.
