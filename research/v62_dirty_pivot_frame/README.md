# Dirty-pivot parity walk, full v6.2 circuit (research only)

Baseline: #428 final raw KMB SHA256 `8fee4d46e66eff350209c9f47d9189ef16cc6fe757ea0b54132be27387755fa7`. Candidate raw SHA256 `de36f0a2e06871774cae66571acd959c5ed00321448b68218e5a3b19879bd385`.

In the phase interval [468125722,472769740), partition unguarded affine runs at nonlinear operations, X/SWAP and source-target conflicts. Within disjoint source/target epochs, synthesize fanouts by pair sharing and a Hamming-distance walk on parity masks using a dirty source as pivot; restore that source before leaving each epoch. Choose only shorter realizations. Check exact affine maps on all 900 basis variables plus the constant, for each replaced run. 127 runs replaced, 439130 fewer CX instructions; HMR, paid gates, guards, and classical operand streams unchanged.

900Q, 498903339 -> 498464209 instructions; 317958 static paid unchanged. Ordinary/fresh mean paid 316088.28125 / 316104.349609375 unchanged. Eight baseline panels, 2624 total executions: all replay result bytes identical to archived #428. Ordinary and Batch165, both histories, zero five counters. Dense 144-lane panels still have 68 restoration errors each and 37/42 phase errors; zero panels still have 68/66 phase errors. No official KickMix run, no new score or paid improvement.

No additional clean ancilla is required by the affine compiler. This is not a nonlinear CRT/quotient seam or a remedy for the roughly ten clean lines. Savings inside a replaced region cannot be counted again if that region is removed. #438's 35109-paid donor remains an unintegrated component.

Reproduce using the companion source and receipt bundle: `python compress.py /path/to/v6_2.kmb optimized.kmb`. Input must be the exact final #428 artifact. Source SHA256 `fe2967d1d6b5e0eeabd6fbddd0ce71bbb92034fad497330798fa67eecb2f6b98`; receipt SHA256 `52558c620ecf51a5f37eecdd17cce4951f104d112ed75a921dd748f6f21e568c`; replay receipt SHA256 `c84c81b018c67ef996af321c502508989ea70fd08e903f70ccdc284767102a13`. Baseline owner panels are not uploaded.

Lean: local parity-walk restoration, fanout and continuation laws; exact concrete affine matrix certificates are checked by the generator, not by Lean. CI must pass separately. No adoption, main merge or submission. Related #438 #439 #440. Literature: Patel–Markov–Hayes, Optimal Synthesis of Linear Reversible Circuits (arXiv:quant-ph/0302002); Gidney, Halving the cost of quantum addition (Quantum 2, 74, 2018); Khattar et al., Verifiable Quantum Advantage via Optimized DQI Circuits (DOI 10.1103/2cxf-9srg).
