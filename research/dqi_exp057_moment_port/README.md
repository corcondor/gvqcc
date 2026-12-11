# exp-057 Bezout streaming checksum port (research only)

Original circuit builder: Syed Asad Ali (Apache-2.0 lineage). Independently reimplemented the checksum recurrence documented in [exp-057](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/tree/dd623ca08335c85a757d6db22a605ae172adaa76/experiments/exp-057), particularly streaming_prefix_kernel.py lines 2509 onwards. No upstream source text copied. Multiply-add gate sequence reused verbatim from GVQCC #326 (#309/#187). Compare #303, #326, #246, #249 before claiming new full decoder architecture.

Scope: supplied point-4 matrix and tags, arbitrary 66 tail field words, dirty checksum. GF(4096) modulus 0x1053. No prefix preparation, root search, nonlinear FMA key equation, or full DQI decoder implemented. The aggregate checksum is NOT a substitute for the 66 individual output values. No splice window identified in the current full parent, and no verified portfolio score improvement.

For h=x XOR 4, s=P(x)/P(4), P(x)=prod_{i=0}^3(x+i):
A_x=A_4+h*a1+h^2, B_x=B_4+h*b1, C_x=s*(C_4+h*K_4), D_x=s*D_4. Factor the sum of A_x*u_x+B_x+C_x*u_x+D_x into four field products and linear terms. For compact v15 D_x is represented as K_x*b1 with K_x=s*K_4; sum(s)=0 exactly, so its checksum contribution cancels. sum(h)=1. Use an invertible linear coordinate change on a borrowed dirty input word, one rank42 multiply-add to the dirty checksum, and undo that coordinate change. No new scratch or HMR.

Local independent byte-serialized tests (not native KickMix):
| | Reference | Fused | Saved |
|---|---:|---:|---:|
| v14 CCX | 5544 | 168 | 5376 |
| v14 ops | 86713 | 31810 | 54903 |
| compact v15 tail CCX | 8316 | 168 | 8148 |
| compact v15 tail ops | 117140 | 31810 | 85330 |
888Q fixtures; compact uses 876 active wires and a 12-bit spectator. 1914 forward and 1914 inverse cases per circuit, zero mismatch. Exact ANF verification of rank42 multiplier, 2640 affine coefficient checks. SHA assertions in port.py verify that the unified generator produces the local circuit bytes (including empty rotation table and zero global rotation). Native and Lean status must be read from CI, not inferred from these Python receipts.

Latest parent identity checked locally:
fe62ecc92e62ffe1b37388d031cd1b5be199cc88c28450fdbd7bfe09782190bb
900Q, 159078348 ops, 318485 static paid. Archived official two-salt receipts: 315844.9447265625 and 315845.7938671875 expected paid, each 102400 shots zero value/phase errors. Portfolio local score 33.706222959984004 / 33.70619275394735. These are inherited receipts, not a new verification. No parent binary, private samples, score archive, or competition data in this commit.

The direct-RHS derivative-quotient screen in exp-057 reported 174672T mean against 36183.74T budget. Avoid porting that EEA as-is. Its supplied checksum v14/v15 is a different, smaller contract. Next meaningful experiment: determine whether a required downstream linear observable in the full decoder factors through the same four moment coordinates; reject when individual nonlinear outputs are required. Do not subtract 5376 or 8148 from the full parent's paid.

Reproduction: `python port.py` (stdlib independent gate replay). `python port.py --native` with kickmix==1.0.0 and numpy (four 256-shot forward/inverse comparisons). Lean file certifies Boolean factor and undo identities plus fixed evaluation-point cancellations, not a whole-circuit Lean proof. No Kaggle submission or merge.
