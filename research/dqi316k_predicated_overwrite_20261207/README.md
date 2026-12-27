# 316k DQI: predicate-indexed overwrite liveness (NOT ADOPTED)

Exact 900Q parent fe62ecc92e62ffe1b37388d031cd1b5be199cc88c28450fdbd7bfe09782190bb, 159078348 ops. Preserve Syed Asad Ali and upstream Apache-2.0 LICENSE/NOTICE. Port four already established HMR-free temporal ledger/alias transfers (#657/#659), NOT additive with #659. The new classical liveness pass deletes 57696 instructions, and a syntactic SSA-versioned single-cube deadness refinement deletes 20 further instructions. All final classical bits are observed. No added HMR or Q. Exact child 85acb3a227c0fa18429bc55b16e165558134fb3599f895c9ca4c9d86c455905f, 159020642 ops, 318481 static paid, 80756 HMR.

Native KickMix 1.0.0 independent paired raw-S sampler (not official distribution): two weight35 panels of 128 each, 144 stratified all-weight shots. Exactly 4 fewer executed CCX per shot, same HMR/CCZ/CSWAP; all 900Q and phase hashes and all 694204 classical bit hashes identical, 0 ordinary errors, 71 inherited stress union failures. Ordinary mean 315865.38671875 -> 315861.38671875. New liveness improves operation count, not additional paid. The native receipts and independent sampler, negative XAG closure audit, full DQI compressed binary, and assembly tool are in the owner companion archive. No full correctness, new official score, or reaction-depth claim. Do not merge, adopt, or submit.

Reproduce only against the exact pinned raw parent (do not run on different hashes):
```bash
echo "fe62ecc92e62ffe1b37388d031cd1b5be199cc88c28450fdbd7bfe09782190bb  reference.kmb" | sha256sum -c -
g++ -O3 -std=c++20 compact.cpp -o compact
g++ -O3 -std=c++20 predlive.cpp -o predlive
./compact reference.kmb intermediate.kmb
echo "c78b503436d32addaa9d79e8d9e6e8b3aeb7cc62347d01177a94221d2188ff9c  intermediate.kmb" | sha256sum -c -
./predlive intermediate.kmb dqi.kmb
echo "85acb3a227c0fa18429bc55b16e165558134fb3599f895c9ca4c9d86c455905f  dqi.kmb" | sha256sum -c -
```

Claude: replace DQI only in the exact existing measurement handoff (archive SHA a1c3ff95a0b5af45e2ed9952ab484ad143699bdd1916ceebd6094b9fbe94208d); keep 17 other members byte identical. Measure both salts and native reaction depth using existing official verifier. Strictly distinguish new diagnostic result and official measurement. The Lean proofs concern local Boolean dataflow/phase laws and arithmetic only, not extraction or complete DQI correctness. #658 capacity bound unchanged; no admitted general retained-inverse transfer. No private raw circuit or test data committed.
