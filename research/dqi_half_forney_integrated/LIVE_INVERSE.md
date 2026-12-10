# 889Q live inverse frame (research only)

Reuses #655/#672. The intermediate GF(64) norm and reciprocal remain live through scaling; 12 other bits are reused for the scale temporary. HMR of the GF(4096) result is compensated using the still-live GF(64) reciprocal. Recompute only the 9-paid inner GF(8) norm/reciprocal, then repay and clear all live intermediates. Per compute/erase pair: 132 -> 75 paid. 49 pairs in each of two directions save 5,586 paid against the #672 recorded macro schedule. This is not a matched rerun of #672.

Physical Vercel generation and independent serialized C++ replay: 889Q, 280539 paid, 29725052 ops, 64419 HMR, 64 fixed-profile cases and two measurement histories. See live_inverse_receipt.json and live_inverse_execution.log.

Scope: monic squarefree degree-35 locator, fixed descending Euclidean profile 16,...,0, irreducible quadratic ghost padding plus optional zero root. The input is (P,N), N = sum e P/(X+x), not 70 raw syndromes. No general degree-drop support, no repeated x=1 padding validation, no Native KickMix, no Lean, no official score. The raw KMB was generated and checked but was not transferred out of the expired ephemeral sandbox. The recovered source was fetched back from GitHub and its SHA-256 matched the exact measured Vercel generator. Compare binary hashes on rebuild. Do not adopt or submit. Historical #671 897Q/190871 paid has different domain and width; this branch does not outperform that component in paid.

## Reproduction
From the directory containing solve.py, deferred.py, packed_return.py, forney.py and integrated.cpp:
```sh
python shared.py
g++ -O3 -std=c++17 integrated_shared.cpp -o integrated_shared
./integrated_shared forward.kmb reverse.kmb combined.kmb
python build_replay.py
g++ -O3 -std=c++17 replay_shared.cpp -o replay_shared
./replay_shared combined.kmb 772113
./replay_shared combined.kmb 99173
sha256sum shared.py forward.kmb reverse.kmb combined.kmb
```
Check the existing integrated.cpp CLI for additional fixture arguments as needed. Compare raw binary hashes to live_inverse_receipt.json.
