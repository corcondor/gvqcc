# Paid orbit transport — research only

Baseline: PR #392, raw SHA-256 10e625765c1a999b02815e44da4e2143dd1ede6931a3ae6e4a1c312d0954e894.

Candidate raw SHA-256: 67740e9854f6defe3088a215eb6477dd6327a4ead12d86f4465ff4c5626a8a6b.
900Q, 497703858 instructions, 311200 CCX + 6650 CCZ + 108 CSWAP = 317958 static paid.
Three predetermined 1024-row orbit blocks, exact full 4025-guard support admission, fixed final trace-dual invariant nu. Classical selector only; no new tensor rank claim.

Paired independent full-circuit replay against archived #392 receipts (two HMR seeds; 1312 inputs each):
- ordinary 512: 161837508 -> 161837497; fresh 161845735 -> 161845724.
- captured 512: 161856124 -> 161856113; fresh 161866093 -> 161866082.
- dense and zero panels unchanged.
- total executed CCX -40, CCZ -4. Ordinary mean 316088.8828125 -> 316088.861328125.
- output syndrome/phase and error counts unchanged; dense restoration 68 per seed; raw phase failures remain. This is NOT zero-error verification.

Exact tested generator: blocked3_orbit.cpp.gz.b64 (decode with base64 -d then gzip -dc); decoded SHA-256 29b3085acd60609b5a7bd46d2c4800ac693f9b76b3a59c1ed7dd25c662d14f01.
Source ZIP SHA-256 e6de28ab62e611e74cb315e9c1748530520f6eabfc2850be294554a33aabe0eb includes dependencies, coefficient file, audit, scan sources and receipts. Related reproduction sources are in #387.

Whole-circuit span/canonical/quadratic scans found zero admitted paid substitutions (bounded scan, not a lower bound). No new <=97 multiplication tensor. The 351-orbit spectral recurrence reference reduces classical products, but its current estimated paid budget does not justify replacing the root tests. Four-block orbit exceeds instruction cap; TOP6 variant regressed aggregate cost.

No official score, native KickMix, Lean, 102400-shot verification or submission. Static paid unchanged; gain too small to justify adoption. Preserve baseline and do not merge this candidate as a competitive improvement.
