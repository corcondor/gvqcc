# v6 + #417 physical temporal union (research, not submission)

## Decision and provenance
Choose #414 v6 as the actual 316k DQI research parent and the #417 balanced-forest scheduler as the physical optimization. #415's 17 elliptic tensor substitutions are paid-neutral and add 2064 instructions; reuse its tensor mathematics only, not those substitutions. #419's zero-phase58 full repair is separate and increases ordinary paid. No claim that any of these satisfies the repository's final acceptance constraints. Chemistry reference is now #421, not #417: its depth model improved further from 80514 to 76610 with 3262 paid/pass and 301968 ops. Its independent and official default/fresh evidence is archived; not rerun in this session. The Chemistry HMR event order may differ; only corresponding histories are equivalent.

## Measured
Reconstructed #414 v6 raw SHA256 3013ccfa1ab2ffdccd5493dd3f65afaede3a530225a4112d62435c70f8dfbd37 byte-for-byte from the v5/mux/selector inputs. Generated the actual full 900Q balanced candidate raw SHA256 79913c5bb182be38179a71deadd7a55874fea936a856da120f4aca56bd247509. 498539307 instructions, 475147 classical bits, 317958 static paid. 226622 fewer instructions than v5, exactly the existing #414 saving. No paid reduction. 4025 active-entry zero-scratch certificates and independent whole-tape record comparisons: all 498539307 records checked, 498414532 outside replacement blocks identical, 84525 records modified, 169805 operand entries changed. All thirteen-leaf AND products, three-root coverage, live repayment factors and original measurement coin slots verified in both trees. Each computation depth 10→3; not total runtime or official reaction depth. Eight full C++ panels (2624 executions) match archived v5 output and per-lane paid byte-for-byte. Ordinary/fresh 512 means 316088.302734375 / 316104.37109375. Dense 68 restoration errors per history and zero phase 68/66 remain. No native KickMix or official DQI score run. See receipt.json.

## Recipe
Use the source archives GVQCC_GrayTransport_Integrated_Sources_Receipts.zip, GVQCC_GrayTransport_v6_Implementation_Sources_Receipts.zip, GVQCC_3262_v5_Temporal_Lean417_Research.zip and the accompanying temporal-union source/receipt archive. Build #414 v6 per its README, assert raw SHA above. In the union archive, run:
```sh
g++ -O3 -std=c++17 p417/dqi/balanced.cpp -o balanced
./balanced v6.kmb v6_balanced.plan
python apply_v6.py v6.kmb v6_balanced.kmb v6_balanced.plan
g++ -O3 -std=c++17 verify_tree.cpp -o verify_tree
./verify_tree v6.kmb v6_balanced.kmb v6_balanced.plan
g++ -O3 -std=c++17 -march=native v6/replay.cpp -o replay
./replay v6_balanced.kmb /path/to/panel.bin result.bin
```
Assert candidate SHA; compare each result with archived matched v5 bytes. Never reuse v5 byte offsets on v6. No raw circuits or fixtures in GitHub.

The source checker represents each live AND as a disjoint subset of 13 original leaf labels; all cleanup controls are checked before deletion in reverse topological order. The separate generator checks zero scratch with conservative ternary propagation. Lean inherits 12 #417 laws and adds 6 (forest-wide arbitrary permutation, full phase repayment, guarded composition, exact shared-guard cost, resource arithmetic). These are semantic lemmas for the explicit premises, not a proof of the C++ parser/abstract interpreter or of the DQI algorithm. Future cost search may use shared live products only when guard versions, lifetime, phase and full paid are proved; no hypothetical savings counted.

References inherited from #417: Maslov et al. https://arxiv.org/abs/quant-ph/0604001 (commutation), Amy et al. https://arxiv.org/abs/1303.2042 (count/depth distinction), Gidney https://doi.org/10.22331/q-2018-06-18-74 (measurement uncomputation), Patel et al. https://arxiv.org/abs/quant-ph/0302002 (linear synthesis). No new claim about their asymptotic results. Preserve licenses/NOTICE from source archives.

No main merge, adopted-circuit change or submission. Final repository admission still requires <316000 paid, all errors zero, official validation and width/instruction caps.
