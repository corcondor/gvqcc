# Adjacent Euclid rows: joint Wronskian phase conversion (NOT ADOPTED)

Owner requests an algorithmic correction, not a 334k fallback or equivalent local gate rewrite; 889Q, approximately 310–315k paid and zero phase/restoration errors take priority over the historical 315072 value. This record does not claim those conditions are met.

For s_j=sum_i w_i a_i^j, j=0..69 (w_i=e_i a_i), define B=sum_j s_j X^(69-j). EEA on X^70 and B gives adjacent unnormalized denominators A,D and remainders r_A,r_D. Set N_T=(TB+r_T)/X^70. The adjacent determinant gives A N_D+D N_A=1. At a root a of the correct squarefree D, w=N_D(a)/D'(a)=1/(A(a)D'(a)). Define C=sqrt((AD)'); its coefficients can be formed by two odd/even half-degree products. Then gcd(C,D)=1 and V=C^-1 mod D satisfies V(a)^2=w. For public trace-dual mask T, Tr(T(a)w)=Tr(sqrt(T(a))*V(a)). Only one amplitude-conversion polynomial inversion is needed; separate numerator formation and derivative inverse followed by product are unnecessary. Do not independently normalize the EEA rows without accounting for the determinant scale.

Independent C++17 CPU replay on raw 70 moments, GF4096 modulus 0x1053: 3392 cases covering weights 0..35 including 1088 constructed singular leading Hankel cases. Unknown support is located by evaluating the computed D over all nonzero field elements, not supplied to the algorithm. 60448 support points recovered. Zero phase/locator mismatches. A deliberately premature penultimate-EEA reference has 1604 incorrect phases on those same cases; this is NOT a replay of 61c77130 or a measured physical repair.

Comparison isolates amplitude polynomial construction after the common EEA, excluding the common decode/scan and counting nonzero GF products (not paid):
- Direct N and inverse derivative: 4675696 products, 37548 inversions.
- Joint Wronskian: 3752589 products, 62654 inversions.
- Weight35 (96 cases): mean products 3997.12 -> 3164.97; inversions 19.9896 -> 35.6562.
- Alternative half-derivative reference costs 6818481 products; use the cheaper direct comparison as main baseline.
- The increased inverse count and physical scheduling must be addressed, no actual gate savings inferred from arithmetic counts.

Standalone tested source SHA256 8e3b0ae0d18ba9bd59eb1362b0b797f358cdf3d8ce832b4b0c02e39de5e88aab; receipt SHA256 cc6d285e6ad6e8477791aa0369f2883a86f2e8b6de674459adec9899519311a0. Session ZIP GVQCC_joint_wronskian_phase_research.zip SHA256 13f0b47114c3e15f445907a4c1accb4d4a4948c011357258e893b6349a21690c contains standalone source, receipt, README, checksums. Source and binary ZIP are not attached to GitHub by this record.

No current full 61c77130 splice, quantum width proof, native KMB, Lean, or official salts. Not an adopted/submission candidate. No score claim or 334k reconstruction.
