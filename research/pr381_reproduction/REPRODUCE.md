# PR381: exact guard admission and sparse chart
Research only; do not submit. Parent is adopted Gray128 SHA256 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0. Decompress the parent into base.kmb. All commands from archive root. Compiler g++ C++17; python numpy/KickMix 1.0.0.

```
g++ -O3 -std=c++17 pr372/observed/splice.cpp -o splice
./splice base.kmb mux_adjoint.kmb pr372/observed/patch_2173.txt pr372/observed/patch_2234.txt pr372/observed/patch_2235.txt pr372/observed/patch_2236.txt pr372/observed/patch_mux*.txt
g++ -O3 -std=c++17 extract_c.cpp -o extract_c
./extract_c base.kmb > coeff.txt
g++ -O3 -std=c++17 orbit_joint.cpp -o orbit_joint
./orbit_joint mux_adjoint.kmb coeff.txt orbit8.kmb 8
g++ -O3 -std=c++17 hybrid_sparse32.cpp -o hybrid_sparse32
./hybrid_sparse32 orbit8.kmb joint8_sparse32.kmb
g++ -O3 -std=c++17 pr372/joint/hybrid32.cpp -o hybrid32
./hybrid32 mux_adjoint.kmb repaired372.kmb
g++ -O3 -std=c++17 pr372/joint/segment_index.cpp -o segment_index
./segment_index joint8_sparse32.kmb > joint_segments.txt
./segment_index repaired372.kmb > repaired372_segments.txt
python verify_split.py joint8_sparse32.kmb joint_segments.txt receipts/official_joint_2048.json 8
python verify_split.py repaired372.kmb repaired372_segments.txt receipts/official372_2048.json 8
python joint_sdk.py
python chart_check.py
g++ -O3 -march=native -std=c++17 pr372/next/audit_matched.cpp -o audit_matched
for f in pr372/toe/panels/*.bin; do ./audit_matched joint8_sparse32.kmb "$f" "receipts/$(basename "$f")"; done
```
Checksums in receipts/raw_hashes.txt. Candidate is 900Q 317988 static, 597222389 ops. Paired 2048-shot official-source adapted verifier costs are actual measurements but NOT the standard official evaluation; no leaderboard score. Candidate does not outperform adopted parent on matched ordinary mean, retains dense errors, and increases instructions. Lean local proof source and CI: https://github.com/corcondor/gvqcc/pull/381 .
