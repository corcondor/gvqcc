# Chemistry 3262: causal multi-anchor resynthesis

Research only. Parent is PR #422 iter4, commit 546b749ba891729da856046833fe4a92fae9cd7c. Latest parent NPZ SHA256 dcc713f35fcbe66ea80225b81363a8801893a9dbbf1ebf52f89b1b6ebfd06988. Baseline re-read in independent serialized interpreter: 3262 CCX/pass, 128Q, 301789 ops, 36570 transitions and 3671628 phase/address checks, zero discrepancies. No altered KMB, paid or depth gain, new official evaluation, or score improvement.

## Distinct experiments
- Formal product SSA: extract each CCX increment as a coordinate; combine downstream linear value consumer columns and polar HMR phase derivative columns. Rank sum 1893, joint nullity 1369; derivative constants checked on kernel basis. Delete two causal anchors s<t by proposing p'_j=p_j+u_j p_s+v_j p_t; both column directions must lie in the joint kernel. Each altered increment must have polar rank <=2. Across all 15 banks, 353968 anchor pairs, 263 joint 11 choices, 8 choices beyond independent singleton spans, 6 nontrivial coupled linear systems. None consistent even after relaxing per-row mutual exclusion. Six explicit one-coordinate annihilators are checked in ConcreteSeparators.lean; not a formal proof of the extraction.
- Care-set factor cosets: on all 2438 legal forward/backward packed rows, let V be the original live affine span excluding the paid destination. For each of three possible fixed factors f in {a,b,a+b}, quotient by V+fV. Historical pair p_s,p_t can be absorbed by a common factor iff their residues agree. 9786 cosets, 1061904 history projections, 22362754 raw factor-pair collisions, 7682297 distinct pair/survivor options, 197890 singleton options, 17085 options beyond independent singleton spans in 8322 nontrivial coupled systems. No relaxed solution. The original V may not be available after anchor deletion; no in-place allocation is asserted.
- Three-anchor clusters: all 15 banks, anchor index span <=5. All seven nonzero masks permitted at a later survivor if factor-coset membership permits. Relax exclusivity in three copies of the quotient. 32020 clusters, 1788176 triple options, no relaxed solution. Not an exhaustive test of all possible triples or architectures.

## Mathematical boundary
C U=0 with fixed identity anchor rows and causal support is a necessary condition of this restricted fixed-consumer translation model. Linear span inconsistency excludes the model, not general synthesis. A surviving witness would still need exact choice compatibility, modified-state liveness, phase correction and physical allocation. The 1369-dimensional kernel does not equal gate savings. The stronger architecture is to regenerate nonlinear consumers and their HMR phase functions jointly at a cut, not simply translate fixed product coordinates. #424 and #426 already tested local dirty-rank exchange and deletion/reentry, respectively; do not repeat those tests unchanged.

## Reproduction
Use iter4/ from #422 archive. Companion ZIP GVQCC_3262_MultiAnchor_Cosets_Lean427_RESEARCH.zip SHA256 fbb84f4a3d6ff4bbbb4ae48c4a9a904d09c45cb955392a13c9b5aa3fd3604308 contains exact scanners, per-bank hashes, numerical receipts, separator certificates and inherited parser/verifier. No raw angle tables or KMB committed.
```sh
python multi_anchor.py /path/to/iter4 two_anchor.json
python care_anchor.py /path/to/iter4 care_anchor.json
python three_anchor.py /path/to/iter4 three_anchor_all.json
python certs.py /path/to/iter4 formal_separators.json
python verify_native_extended.py /path/to/iter4 --out baseline_independent.json
```
Receipt SHA256:
- two_anchor.json eae1d2981a2471c6bb66e45d9d60cf5dc354e82831b2fbea52670a8c7d03d4f9
- care_anchor.json c8079e95ed12bdfe0816ff37d00f2a96df11fb330206d6be8b23e62dd760127f
- three_anchor_all.json e01cf4e12a74ed952c460ad2ea1fe919fe88171e98a724c32f5be0572c604d1f
- formal_separators.json 67fcfe3de8d935922efd56d04c2995f079599f2430c35878ea35647ba63928d6

## Lean verification
Proof commit 1c67121b0860b503dd89a47c016b906ecf6b8e6a, run 46532971066, job 142251442994: Lean 4.35.0 warnings-as-errors, 13+8=21 axiom audits PASS, including six extracted formal separators. No sorryAx. Scope: generic local laws plus numerical formal-separator checks. Not a proof of whole-circuit correctness, exhaustive general synthesis or the care-set extraction.

## Literature
- Meuli, Soeken, De Micheli, Xor-And-Inverter Graphs for Quantum Compilation, npj Quantum Information 8, 7 (2022), https://doi.org/10.1038/s41534-021-00514-y. Relevant to AND-node count and nonlinear DAG restructuring.
- Paradis, Bichsel, Vechev, Reqomp: Space-constrained Uncomputation for Quantum Circuits, Quantum 8, 1258 (2024), https://doi.org/10.22331/q-2024-02-19-1258. Relevant to lifetime/allocation and uncomputation under a width budget.
- Internal PRs #421, #422, #424, #426. No adoption, main merge or submission.
