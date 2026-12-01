# Public-mask adaptive trace-code shortening (research only)

## Immutable targets

Use the verified r3262 package in #447: DQI SHA prefix 24e9d894b98af548, InvSqrt cd60b936c9354d85, Chemistry 3262.0; combined official score 33.343589. Neither exact current DQI nor exact InvSqrt binary was available in the recovered archives. The older full package contains different hashes; do not silently substitute it. No new full KMB, paid improvement, official score, submission or merge. #392 cannot be claimed to pass the official verifier because of its memory failure.

## New architecture and measured model experiment

Extend #446 (based on the older v5 chart, not the r3262 KMB). Let R be the 250-by-4024 independent binary parity checks for the first trace-pair products. If J is the set of publicly known inactive products, select a nonzero t from the kernel of R[:,J]^T and form c=t^T R. Then c is zero on J and c.p=0. The kernel has dimension at least 250-|J|. Choose the last active index j in the support as pivot. Accumulate c_i p_i on a clean ancilla before j while the source product already exists; use this ancilla in place of p_j. At its HMR, local pivot controls repay the same phase debt because the accumulated value is exactly p_j. This can remove one logical product per usable check IF the original first-product lifetime, controls, guard semantics and 900Q schedule permit it. The HMR local identity is not a proof of the physical scheduler. Selection must depend only on valid public classical controls; no private polynomial or verifier seed is used in the selector.

Reproduce with python adaptive.py PATH_TO_PR446_COMPANION_ARCHIVE_EXTRACTED (code.npz and relations.npz from the #446 reproduction archive). 512 arbitrary degree <=35 polynomial coefficient vectors (seed 20261201), reused across six synthetic guard regimes; k fixed inactive points plus independent 1/4096 inactive probability. These are not captured r3262 guards, not native KickMix or official samples. The selector only reads the inactive set and the code matrix. Results:

k | min/max dim | mean dim | eligible /512 | mean check weight | value-and-phase comparisons
0 | 245/250 | 249.041015625 | 512 | 1889.625 | 1024
70 | 176/180 | 179.10546875 | 512 | 1917.97265625 | 1024
128 | 117/122 | 121.048828125 | 512 | 1884.22265625 | 1024
249 | 0/1 | 0.61328125 | 314 | 1914 | 628
250 | 0/0 | 0 | 0 | n/a | 0
300 | 0/0 | 0 | 0 | n/a | 0

3700 comparisons, zero mismatches; each selected pivot compared for two measurement outcomes. This does not validate the complete phase circuit or prove independence of all mask patterns. Dense checks require ~1900 accumulator CXs each. Additional clean line, scratch scheduling, classical elimination instruction costs and exact physical guard correspondence remain unresolved. No extra clean ancilla is assumed free: #446 documents ten observed-zero scratch already in use and 50 varying history wires. Current 24e9d894 must be acquired and analyzed before a physical patch.

## Rejected gauge family

For k=0,...,4094, apply the nonzero monomial multiplier r^k to L(r). Trace pair support is bounded by 0, (k+j)2^s and (k+j)2^s+(k+l)2^t mod 4095 with odd t-s, j,l in 0..35. Exhaustive C++ enumeration: minimum size 3774, attained at k=0; no smaller bound. No complete missing-frequency residue class modulo any proper divisor h>=35 of 4095. Thus this *spectral-support certificate* cannot yield a nonzero relation confined to a single proper multiplicative coset. This is not a lower bound on the true function support or all possible relation codes. It also follows from the shift-5 interval of length 1156: maximal proper divisors 819,585,315 are covered directly; at 1365 the complement is a 209-point short arc, which cannot contain any entire nonzero doubling orbit. Zero frequency is always included. Lean checks the interval decomposition, finite orbit certificate, short arc diameter, conditional dimension arithmetic and local pivot/HMR laws; it does not certify the complete Fourier or linear-algebra pipeline.

## Literature

Khattar & Gidney, Conditionally clean ancillae, arXiv:2407.17966 (conditional scratch reuse; no claim of a free line).
Delsarte trace code/subfield subcode duality as used in #446. Keep the current memory constraint from #447; classical selector cost and all reverse/phase gates must be counted.

## Acceptance

Exact parent and new full KMB hashes, physical widths and complete paid including inverse/restoration; official dual-salt 102400 DQI + stress panel, official score and memory. InvSqrt stays on the exact cd60b936 baseline and #163 single complete-oracle constraints. No partial component is promoted to a competition result.
