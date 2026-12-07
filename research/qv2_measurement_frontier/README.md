# QV2 m4 889Q — inverse-transpose measurement frontier (RESEARCH ONLY)

Pinned parent: PR #666, raw SHA256 b90f4b9cd373ebabc15be055a0974d5a5fc18d0fa6f50dc5e4b178dda3e63692. PR #667 was also checked but #666 has the lower matched measured paid. No substitution with the separate 900Q lineage.

Candidate SHA256 a833f89f27c38eebb10dd92d90e44419188727fc564b41e0462d5e17ce3cd4ec. 889Q, 128482624 ops (+102), 333631 static paid (-17), 457252 classical bits (+51 fresh private bits, cleared after use); static HMR count unchanged (65290).

## Exact transformation
Retire a terminal Toffoli t ^= a*b before an affine map A and complete HMR of that map's support. With x the original register state and m the old outcome mask, set n=A^T m. Then
  m·(A(x + e_t ab)+k) = n·x + n_t ab + m·k.
Measure t first, immediately repay its debt by a CZ controlled by n_t, then measure the remaining wires. Write the original classical destinations using m=A^{-T}n and compensate affine offset. Both outcome vectors are uniformly distributed by invertibility. Fresh private bits are zeroed after restoration. Guard scope is preserved: each accepted replacement consists of contiguous unconditionally encoded gates in the same surrounding scope, with no intervening classical writes. This is not removal of a reset without phase correction.

Physical 17 occurrences have order (t,a,b), matrix rows (3,1,4), offset 1, inverse-transpose rows (2,3,4). Compiler verifies the matrix and all 128 possible x,m,v assignments for each three-wire site. Vercel Sandbox independently checked all 168 invertible 3x3 binary matrices, all affine offsets, x, m, v: 172032 identities; 64 concrete nonlinear identities. Session stopped. Lean verifies concrete phase and coin bijection; NOT a formal proof of every instruction of the 889Q circuit.

## Measured full-circuit results
Native KickMix 1.0.0 same source-distribution fixtures and seeds, 4096: parent total 1363719055 -> candidate 1363649423 paid, means 332939.2224121094 -> 332922.2224121094, all 16 batches save exactly 4352 paid, errors zero. The 4096 run was collected across interrupted and resumed batches; all indices 0..15 present. Separate simultaneous paired 512: 332938.033203125 -> 332921.033203125; raw quantum/phase/public-mask differences zero.
Native broad-weight 1024: 332939.0439453125 -> 332922.0439453125; both 108 value errors (including 8 scratch errors and 58 phase errors in shared failed cases), zero phase errors on restored inputs, zero mask errors, raw differences zero. Independent coupled-outcome C++ replay on these 1024: all 889 qubits, all old classical bits, zeroed new bits, raw phase agree; exactly 17408 executed CCX saved; CCZ/CSWAP/HMR execution unchanged. Both 108 inherited value failures.
No official 102400x2 evaluation, new score, general-input repair or adoption. Do not merge or submit.

## Negative searches
44,201 HMR runs; 1693 terminal CCX candidates; 17 admitted with internal affine support. Extended scan allowing live affine outputs admitted only the same 17. Bounded exact-checked migrating product-cache scan: 279919 product keys, 1916 repeats, 1801 bounded pairs, 61195 clean intervals; zero feasible moving or fixed host path under the modeled conditions. Dormant-host span screen: 1,039,985 attempts, zero exact dependent host. These are restricted, conservative screens, not global impossibility certificates. No gain from these scans credited.

## Reproduce
Run g++ -O3 -std=c++20 frontier.cpp -o frontier; ./frontier parent.kmb child.kmb after checking parent SHA256. Check child SHA and emitted CSV before evaluation. Use the companion reproduction archive with exact fixtures, full native and independent replay code/logs and upstream Apache-2.0 LICENSE/NOTICE. This branch contains the physical whole-tape rewriter and Lean certificate, not raw binary.
