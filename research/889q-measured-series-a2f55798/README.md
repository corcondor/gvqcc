# Rejected DQI research candidate a2f55798

This is NOT a competitive 285k implementation. Both official salt pilots are clean but dramatically over budget. The full official verification and Lean run were not completed. No adoption, merge, submission or score claim. The source is reconstructed from the executed command, not retrieved from the stopped Vercel VM. Original KMB could not be archived. See receipt.json for measured values and hashes.

## Obstruction to fixed erasure
For E(X)=prod_{j=0}^{32}(X+2^j) and 38 distinct remaining points x_i=2^{33+i}, choose e_i=1/(x_i E(x_i) prod_{j!=i}(x_i+x_j)). By Lagrange interpolation, sum_i x_i^d/prod_{j!=i}(x_i+x_j)=0 for d=0..36. Split the points into two groups of 19. Both valid inputs give equal 37 filtered moments but different raw syndromes and different phases for a mask supported at one bit of the first point. This rules out an exact phase decoder that observes only those filtered moments, not an algorithm using the full syndrome. A shorter kernel cannot fix this information loss.

Retain upstream Apache-2.0 notice and attribution (Syed Asad Ali); use the previous research branch's original source and splice procedure. No verifier seeds or sampled values enter the generator.
