# 889Q selective-risk two-Hankel audit — 2026-12-11 — NOT ADOPTED

User target: keep the correct portions of the short 285k circuit, repair only structurally unsafe portions, allow modest added paid, require zero observed phase/restoration errors in both fresh official salts. No salt/input tuning or external input labels.

Archived official full parent: 61c7713015369f36f30b464253113cb68a5405c0d5a75efe8926db049ac82f85. 800 archived batches, 204800 shots. Re-audited from the archived sqlite receipts.

| paid class | weight | shots | phase errors |
|---|---:|---:|---:|
| <10000 | <=34 | 23428 | 11629 |
| <10000 | 35 | 712 | 372 |
| 10000..<330000 | <=34 | 153116 | 0 |
| 10000..<330000 | 35 | 4276 | 2100 |
| >=330000 | all | 23268 | 0 |

The paid classes are diagnostic proxies, not physical branch predicates. No use of official inputs to tune a candidate. Middle-class weight35 alone is the observed structural failure class; the cheapest class has about half wrong phases regardless of weight.

Budget thought experiment: replacing middle weight35 costs with the full-arm archived mean adds 288.074/282.439 paid to overall default/notebook mean. Under a 290000 mean cap the new short arm must average <=48072.28/48227.98 if all other costs unchanged. At 285000 cap <=5628.44/5833.35. These are counterfactual estimates, not measured circuits or feasible dispatch. Never multiply coherent branch gate counts by a quantum predicate probability without verifying actual execution accounting.

## New CPU two-shift rank35 repair
H_s[i,j]=S_(i+j+1+s) for i,j=0..33, s=0,1. For distinct 35 nonzero support points x_i and independent uniform nonzero amplitudes a_i, Cauchy-Binet gives determinant zero iff sum_i u_i*x_i^(-s)=0, u_i=1/(a_i*x_i*Delta_i^2), Delta_i=product_{j != i}(x_i+x_j). Condition on 33 independent u_i; the remaining two satisfy two independent linear equations. Both charts singular probability <=1/4095^2 conditional on weight35. Weight35 probability 0.02766592414812061 gives union bound 0.0003378837628 across 204800 draws, for this specific hazard only.

Shifted chart uses S2..S69 for monic A of degree34 and C=H_1^-1 e33. Let r=sum A_j*S_(j+36), rho=sum A_j*S_(j+1). A35=X*A+lambda*A+r*C with lambda=r*(sum C_j*S_(j+1))/rho. Nonzero r,rho follow from Vandermonde rank at weight35 and nonsingular H_1. Check all 35 raw recurrences. Both singular: CPU BM fallback.

Actual independent C++ experiment (not KMB):
mode cases ordinary first_chart shifted_chart BM_fallback wrong_locator
0 131072 127477 3593 2 0 0
1 4608 4480 128 0 0 0
2 4096 0 0 4096 0 0
3 512 0 0 0 512 0
Modes: natural benchmark weight distribution, balanced weights, forced first singular, forced both singular. Known supports used only for input creation and verification. Total 140288, zero locator mismatches. No phase verification in this CPU experiment.

Local archive GVQCC_889Q_risk_concentration_61c_audit.zip SHA256 9be4c740376db083f74b5994e2219a613f3795d442325df947fb06c8f7994d81 includes exact tested C++ source, weights, log and receipt audit script. Source two_shift_repair.cpp SHA256 f392382752f9f3c23d92f9639468015e7fa78ed918c57437d1bfab2043d31a87.

## Blockers
61c exact full binary not recovered; archived receipts and rebuild sources are available. The generic short arm must actually reconstruct phase for unknown support. Two-Hankel fix does not solve that. Physical extraction, coherent integration, new full KMB, paired Native, Lean, and official both salts remain unperformed. No score or adoption claim.