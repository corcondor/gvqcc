# 894Q fixed-profile unit chart exchange; native KickMix verified

Exact #515 parents, not general DQI. In each of the two 1161-macro converter directions, the only writes to work word 70 are one at 969, division by word 34 at 970, Frobenius +1 at 1024 and -1 at 1089, multiplication by word 34 at 1125, one at 1126 (indices in forward order). Word 34 is unchanged across the entire interval. The legal nonzero chart condition is required. On these boundary states, replace each field scale by t ^= inverse(s) ^ 1, an involutive Clifford operation. Exhaustively checked all 4095 nonzero GF4096 scalars. Original two inverse-cache stages still live, so no new inverse computation. 78694 -> 78610 paid per converter, 168 unconditional paid saved in the full tape. All 18 serialized operand streams checked per splice.

| profile | parent dense | candidate dense | instructions | SHA-256 |
|---|---:|---:|---:|---|
|34|223629|223461|19733364|3685a159fe41647585c0093a22c39b880d0a1ab04b30fc19e31172d1c0743713|
|33|228013|227845|19824988|73e87a130d3660519980d0787b862ee5f16e1b35fb0915eb8ec2609b0d693753|
|30|243241|243073|20249484|47326cc193e72c73abf5e8507db9715618ca2b05286a4a5a98dbac67bb6dc389|
|26|274285|274117|21273448|c5dc3f3bc4f8f25a2902c233688b8512ce077651e8a3bf54c3b618b58adff426|

Independent C++ AVX512 candidate replay: 7168 cases, all five counters zero. Profile34 uniform 223454.376953, mixed 216782.394531.

**Actual native KickMix 1.0.0:** recovered #182 GitHub Actions artifact 15182285964, checked wheel SHA256 54f9272f792de4c37104212e331febc865dba66ac929eeb23bf2c48839354c5e; installed alongside numpy 2.2.6 in Python 3.13. Read the full serialized candidate and parent via Circuit.from_file, run Simulator(counting_operations=True) on identical admitted raw-S fixtures and seeds, read registers and phase. 2048 paired dense evaluations per profile (two panels x two HMR seeds), plus 512 each uniform/mixed for profile34: 9216 paired comparisons, 18432 full native executions, no value/ancilla/mask/private-classical/phase mismatches. Every paired measurement reduced num_toffoli_like by 168 per shot. Actual receipts and scripts in research archive. Uniform/mixed native panel is a subset of the larger C++ panel.

Lean: bitwise unit/reciprocal exchange, involution, inverse-precondition semantics, finite write-set and resource identities; not an all-input circuit proof. Reproduction needs exact #515 work tree and original local research bundle. Preserve upstream Apache-2.0 license and NOTICE. #514/#516 assessed; neither provides a general replacement. Official q36c archive and verifier inputs not recovered; no new official score, no automatic submission, merge or claim of general DQI.
