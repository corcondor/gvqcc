# Joint cache and support rigidity (research only)

Stacked on #402. The parent is the 3262.0 paid, 128Q chemistry family, not a new official submission. No modification of the adopted artifact or main.

## Structural reconstruction
Ten banks (2,3,4,6,8,9,10,12,13,14) contain 2101 paid gates, with 820 cache-generation products and 1281 output-tensor products after regrouping. In five banks (3,8,9,12,13), one historical prefix product is outside the common initial-plus-factor space but contributes to the public output. The other 82 cache products have an ordered monotone construction and suffice for every later control. Move the exceptional product into the joint output tensor. Five actual serialized 128Q circuits were rebuilt, then the entire 15-bank family was replayed forward and reverse by the independent packed KMB parser. 36570 transitions, 3671628 measurement-coefficient/address checks, zero discrepancies. 3262 paid remains unchanged; 302078 -> 393707 instructions (worse), so the rebuilt family is NOT adopted.

## Support-rigidity theorem
Let C be the 99-dimensional common pure-address function space in one bank, p=ab, and R_p:C -> F2^Omega the restriction to the support of p. If dim ker R_p=2, then ker R_p is spanned by 1+a and 1+b (the extracted products are non-affine and the factors independent modulo constants). Every exact left factor f in C satisfies R_p(f)=1; hence f belongs to {1,a,b,1+a+b}. Constant 1 cannot be a factor with the other factor in C because p is not in C.

For a dual cache hyperplane ell vanishing on the initial chart, if a,b are not both annihilated, exactly one of the three nonconstant candidates is in ker ell. For that candidate f and original partner r, an alternative partner r+h in ker ell exists iff h belongs to ker M_f (M_f:h -> fh) and ell(h)=ell(r). Iterative exact GF(2) constraint propagation yields rank 82 in all ten banks using just the 1049 support-rigid products, WITHOUT imposing the affine public-output remainder constraints. Thus the entire class of cache-shrinking hyperplanes within the old C that preserve each individual product is obstructed. This does not exclude a different C, non-affine simultaneous changes to the products, or different output directions.

A more general search allowed affine differences for each term and joint output compensation, retaining the three left choices and selecting 3915 hyperplanes per bank. All 39150 candidates fail even factor feasibility. This finite search does not establish global impossibility for the affine-difference model.

## Reproduction
The complete executable source and binary comparison bundle is GVQCC_Chemistry_JointCache_Hyperplane_Research.zip, hash 5049d5331ca34d14d37433ef30be6e621154193b86112b3b86adec2a86080a84. The parent/source pins and aggregate receipts are in receipt.json. Run the archived Python scripts joint_cache_hyperplane.py, joint_cache_exact_complete.py, joint_cache_affine.py, joint_cache_rebuild.py and verify_native_extended.py with base/dfthcsos pointing to the exact parent. No NPZ, circuit binary, private reference data, or raw address rows are committed. The local Lean laws check the support coset and factor/phase identities; they do not formalize the extracted numerical matrix rank or whole KMB semantics.

No new paid reduction, official KickMix, 78016-shot verifier, or score improvement. Do not merge or submit.
