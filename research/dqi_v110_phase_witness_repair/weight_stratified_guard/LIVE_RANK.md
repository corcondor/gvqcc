# Fixed-mask live-span screen for the exact #385 KMB

No circuit was changed: #385 post-DCE SHA-256
9c2eaf6383f096a9cfad72c13c97f70126f491431d5bf6d4d35b372f92cf79d9.
These native tests exclude specific affine interfaces, not generic
nonlinear or measurement-adaptive repair. No mean cost or score claim.

## Method

Center each binary column (across lanes) by XOR with the first lane.
For live quantum wires W and original 840-bit syndrome S,
rank([W,S])-rank(W) exactly equals the number of target directions
not spanned by W on the finite panel. If it is zero, Gaussian
elimination freezes a map including its affine intercept, checked
on independent lanes excluded from elimination. The constant public
mask activates the arithmetic and is the same across every lane.
This does not measure inaccessible quantum/classical information,
nor prove a universal quantum/phase equivalence.

A more directly useful question is to retain a small amount of data
from an earlier state W(t) and then combine it with the final B.
The corresponding calculated deficit is rank([B,W(t),S]) minus
rank([B,W(t)]). Individual wire fingerprints would miss joint encodings.
All linear conclusions are on the tested physical bit coordinates;
they do not require the exact locator to appear in contiguous wires.

## Results from 2,048 legal w17 training lanes

* Full affine readout of S held at the sampled 776,606,000 cut (rank
  W=874), then deficit 24 at 776,626,000 and 48 at 776,646,000.
  At earlier 776,566,000 the rank was 840; the first four original
  words can be read out there with 291 XOR terms and no term uses
  more than seven wire controls. This is a readout, not a stash
  inside the rest of the physical circuit.
* The last sampled W-only zero map recovered all 192 held-out w17,
  64 w15, 64 w18 and 64 w35 lanes. By contrast, the B+W map fit on
  w17 also passed held-out w17,18,35 at several early cuts, but
  failed all 64 held-out w15 at those cuts: 48 is not the cost
  envelope of a universal low-weight repair.
* With B available, each tested early cut through 777,006,000
  supplied all 48 missing w17 directions on the panel. At every
  tested cut from 780,000,000 through the late return, adding all
  900 live value bits supplied **none** of the 48 missing directions.
  Seed recovery from those individual return states was also
  impossible by fixed affine readout. This does not exclude joins
  across several distinct times or nonlinear recovery.
* The final 840-bit B rank is 840 and its joined rank with S is
  888. At the sampled 867,500,000 cut, its state already had
  48 deficit; all subsequent measured cuts had the same deficit.
* Static operand/target scan: all 900 lines are touched and
  written between 776,566,000 and 867,676,481. This rules out
  simply parking 48 words on untouched physical lines, not a
  reallocation across shorter nonoverlapping lifetimes.

Lean file AffineReadout.lean verifies the implication from spanning
input differences and annihilated residuals to the affine
contradiction. The measured ranks remain external certificates.

## Replay

Use the same scope-preserving KickMix 1.0.0 source verifier as the
other receipts. For the broad scan:
`python3.12 live_rank.py exact30_post.kmb`

For the narrow scan:
`python3.12 live_rank.py exact30_post.kmb --cuts 3131123 776565900 $(seq 776566000 20000 777006000) $(seq 866800000 50000 867650000) 867974972`

For an independent w15 scope:
`python3.12 live_rank.py exact30_post.kmb --train 1152 --weight 15 --mode same --cuts 3131123 776566000 867600000`

### Native w15 impossibility within 900 value wires

On 1,152 legal w15 training lanes (and 256 independent w15 holdouts),
the final B has rank 840 and rank([B,S])=936. Its first-eight-word
residual seed alone has binary rank 96. The early-state+final map
learned on w15 recovered 256/256 independent w15 inputs, so the
96-direction gap is tight for this panel. Under a fixed public mask,
at least 96 independent extra features are necessary for any fixed
affine output readout. With 840 syndrome output lines and at most
60 remaining quantum lines, the simultaneous 900Q value-only
affine suffix approach cannot solve this panel, even if all 60
remaining lines are repurposed freely. This does not forbid
nonlinear, conditionally measured, or sequential return schemes.
