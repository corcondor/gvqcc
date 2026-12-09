# General rank 34→35 projective completion (CPU audit; NOT ADOPTED)

Only the 70 syndrome words are passed to the decoder. Supports and amplitudes are generated independently for assertions. GF(4096) polynomial basis 0x1053, primitive element 2.

At the end of 68 moments retain projective Berlekamp–Massey state C,B,p,k,L. If L=34, d=disc(C,68), f=disc(C,69), g=disc(B,69-k). For d≠0, fuse the two fraction-free updates into

    d*p*C + d^2*z^k*B + (p*f+d*g)*z*C.

For d=0, legal weight ≤35 implies f=0. Prefix L≠34, including deliberately singular H34, uses the general two-step continuation. The CPU oracle normalizes only for comparison. The 69-point interpolation construction makes two disjoint legal weight-34 and weight-35 inputs with identical first 68 moments and different 69th moment; it disproves the assumption that the prefix locator necessarily gives 34 true support points.

Reproduction: g++ -O3 -std=c++20 rank_completion.cpp -o rank_completion && ./rank_completion

Actual local rerun exit 0. 5376 locator cases (4096 random w34/35, 128 deliberately singular H34, 1152 broad w0–35), 456 CPU root/amplitude/re-encoding/phase cases; zero mismatches. Additional first68 collision test. The C++ code is a reference, not a KMB emitter.

Integration status: no new full KMB, no new Native KickMix result, no new official two-salt result, no measured paid or qubits for this algorithm. Physical prefix state layout C,B,p,k, and coherent phase-debt repayment have not been integrated. The recovered 4e7b92e7 full KMB is an existing parent, not a newly repaired circuit. Do not treat these CPU tests as evidence of 889Q or 285k paid. No merge, adoption or submission.
