# Möbius Cauchy interpolation + Frobenius orbit phase (CPU only; NOT ADOPTED)

2026-12-09. Target remains the latest <=285k shortened DQI family, pinned 1708540260c05931d0a35edf911507cc100b1f99bec0b0a24788ccee3efde100. Downloaded the 17085402 reproduction ZIP and actual compressed KMB on Vercel; compressed SHA256 e6479748925c87393ca3fb1ac061b231e63d12b42aba226ce24d323eeab6677a matched. No parent verification is counted as a new result.

## New decoder algorithm (arbitrary support, all weights)

Let P=product(X+a_i) over 70 fixed interpolation nodes; H=polynomial_part(P times the 70-moment Laurent series). For the true rational generating function F=N/D, P*N=H*D+T with deg T<deg D. Thus at each node T(a_i)=H(a_i)*D(a_i). Recover a bounded pair A,B (degrees <=34,35) satisfying these 70 equations via projective Mobius elimination. Process samples using rows (v,u), initial (1,H(a_i)). A-step with h=u/v gives (A,B)=((X+a)A'+hB',B'), updates remaining rows (v,u)->((X+a)v,u+h*v). B-step with h=v/u gives (A,B)=(A',(X+a)B'+hA'), updates rows (v,u)->(v+h*u,(X+a)u). Choose the higher available degree with nonzero pivot, handle negative bounds by exact divisibility or redundant-row rules. Reconstruct by reversing steps. A*D+T*B has degree<=69 and 70 roots, hence vanishes. N_candidate=(H*B+A)/P is exact. Cancel gcd(N_candidate,B) to get the minimal locator; all 70 moments satisfy its recurrence. No fixed-support assumption, no full old decoder, no root search. 

For phase, E=N/(X*D') mod D gives the amplitude polynomial (F's residue is e*x). The public trace-dual mask polynomial C is computed with mixed-radix GF(4096) Fourier transform, using 4095=3^2*5*7*13. Group exponents in 351 doubling orbits modulo 4095. Newton power sums U_n=sum_{D(x)=0}x^n satisfy U_{2n}=U_n^2. For each orbit representative r compute a_r=sum_t ([E*C]_{r*2^t mod 4095})^(2^(-t)); phase is Tr(sum_r a_r U_r). The map from E to a_r is binary-linear with public mask fixed. This is exact even with arbitrary amplitudes and anchored roots.

## Executed CPU receipt

Seed 202612091456, 4 cases per weight 0..35, total 144, arbitrary random support, anchor intersections, subgroup-clustered support, two independent uniform masks. Locator errors 0; phase errors 0; all 70-moment recurrences checked. 351 orbits, largest representative 2047. Mean nonconstant field-product count in rational reconstruction/amplitude step 6005.7431; mean Newton recurrence products 6012.5833; mean inverses 90.625. Weight35 means 11944.25,11926,144.25 respectively. These are CPU arithmetic schedule counts, NOT paid gate counts.

## Admission

NOT ADOPTED. A reversible 889Q implementation of the projective interpolation and the compressed Newton phase contraction has not been completed. Current arithmetic schedule is far too costly for the short-arm budget if translated directly to rank42 GF(4096) multipliers. Reusing the high-cost complete decoder or invoking the previous parent-only official test would violate the owner directive. No new full KMB, Native or official result, Lean proof, score update, adoption, or merge. Vercel sandbox stopped. This record distinguishes the new exact mathematical algorithm from a completed physical decoder; no claim that the 285k target is impossible.
