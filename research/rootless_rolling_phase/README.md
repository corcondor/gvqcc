# Rootless rolling phase — cost-rejected research (not a full decoder)

Baseline is immutable #447 r3262 (official score 33.3435893308, DQI 24e9d894b98af548, chemistry 3262.0). #457 exact 36Q integration projects 33.473495609, not verified full package. Exact r3262 DQI unavailable in current runtime; older wrong-hash archive explicitly rejected. No substitution, merge, or submission.

This branch tests a **different ABI** from #456: 35 nonconstant locator coefficients with implicit L(0)=1550 and 35 weight polynomial coefficients, rather than 17 normalized quadratic factors and one singleton. At all 4095 nonzero field points r=alpha^i, perform an invertible rolling coefficient chart, use public E_i to pivot H(r) to the mask parity, apply the phase iff L(r)=0, restore the chart. After 4095 updates each coefficient is restored by alpha^4095=1. H=GJ suppresses ghost root contributions, including repeated ghost roots. Actual #442 chart/gauge correspondence is not proved for #447; no claim raw syndromes are already in this chart.

896Q = 840 coefficients + 50 untouched arbitrary history + 6 clean. Four three-literal subtrees erase their pair flag early by HMR and repay triple debt via classical-conditional CCZ. 900Q = 10 clean and ordinary full AND tree. No 17 chart zeros assumed. Full phase scan for all 4095 points, not a full raw-S decoder. Register packets are inherited from #456 only to serialize the 70 words; their interpretation here is research ABI L1..L35,H0..H34. Public bitmask labels preserved.

Actual serialized output:

| width | instructions | CCX | CCZ | conditional CCZ | HMR | expected dense paid |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 900 | 26883675 | 40950 | 4095 | 0 | 40950 | 45045 |
| 896 | 26883675 | 40950 | 4095 | 16380 | 40950 | 53235 |

SHA256 896 bc9c1dde235c3d9477d139d2f05b3c38df9770f05072454c959750986894dc47; 900 9f64a7977af9872d518d48b3140e88cdb6a56c4ba80104bddaab30aa523f3a7e.

Independent serialized C++ replay: 512 synthetic polynomial pairs per variant, two measurement streams, all five error counters zero. Mixed-mask mean 33681.8710938 / 28502.1171875 respectively (not official distribution). 50 random history bits preserved. Random common ghost polynomial, degrees <=35 and <=34; no claim exact #442 capture. All-ones mean 53236.7592593 / 45045. Uniform random masks modes separately in receipt.

Cost gate rejects the 896Q structure even if a perfect raw-S prefix/suffix shrink were supplied: relative to 4025 nonzero scan sites, +8050 expected paid for 4 fewer wires, exceeding the approximately 2829 paid headroom at 316118/900Q and equal failure overhead (cost Q²T). #456 32472 dense paid remains better *conditional on its packed ABI*; no adding unrelated savings. No score gain.

Reproduction: from extracted #456 companion archive use repro/native.hpp and joint_verify.cpp. Compile scan.cpp (g++ -O3 -std=c++20); run ./scan 896 joint_896_1.kmb raw896.kmb and analogous 900. Use the accompanying verify.cpp with the same native.hpp (g++ -O3 -std=c++20 -march=native), run ./verify raw896.kmb 1 2 and ./verify raw900.kmb 1 2. Original #456 and #448 source/NOTICE retained. No binary or private inputs committed.

References: #442 rootless trace reference, #448/#455/#456 packed chart; Khattar and Gidney, Quantum 9,1752 (2025) doi:10.22331/q-2025-05-21-1752; Berlekamp trace splitting as surveyed in F. Biswas and N. Sendrier, McEliece Cryptosystem Implementation: Theory and Practice, and FLINT finite-field roots documentation. Direct scan was chosen rather than assuming coherent factorization. Lean proves local HMR repayment, product regrouping, mask pivot identity, ghost-zero premise and budget arithmetic, not the whole compiler, actual chart extraction, or decoder.

Acceptance remains #163 and AGENTS.md; no full paid/width/score improvement claimed.
