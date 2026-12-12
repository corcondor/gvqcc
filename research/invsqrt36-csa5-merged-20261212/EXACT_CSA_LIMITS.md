# Exact three-row product limits with fixed boundary

Validated parent: csa5_merged36.kmb, SHA-256 f5f462889794905dc385d7c46a7f7b74b3275da1f98440b7b022dfdfd2facf1f. The three-row window is [15957,16073) after declarations, four positions earlier than the same window on joined_merged36. Both proofs derive all 11,520 distinct local words from the pinned KMB over 3,133,452 legal inputs. The entry values on the used wires have no dependence on earlier HMR coins in the symbolic replay.

## Upper contribution alone with all six lower products fixed

The sum F of three q24 contributions requires exactly three Boolean ANDs, even when both factors are arbitrary affine functions of the 21-dimensional available space and the second AND can use the first. The previous 651-plane test restricted left factors and does not prove this result.

The quadratic quotient has rank 172 and 18 independent relations. All 262,144 coefficient representatives give a minimum alternating rank of six, attained once. Two parallel ANDs would give rank at most four, including when an affine offset is allowed. Any serial two-AND construction has form F = l(ab+m)+L with a,b,l,m,L affine, so F must be affine on l=0. On each of six wholly legal affine flats of polar rank four, l must be constantly one: an affine hyperplane restriction can reduce polar rank by at most two. The resulting constraints leave 64 affine forms; each of the 63 nonconstant forms fails the required exact affine-membership test, and l=1 is the already-rejected one-AND case. The original three upper ANDs attain the bound. The unique rank-six representative has 1,120 unordered three-product plane decompositions, counted independently. They cannot reduce data paid with the six lower products fixed. Phase/liveness changes are a separate objective. The current window uses only free phase corrections (no extra paid corrections), so do not infer a paid saving from rearranging those decompositions alone.

## Whole window, changing all nine products but confined to the old trace

We separately remove the previously fixed three first-column products. The input rank is 15, input-plus-output rank is 18, and the old nine-product trace rank is 24. A circuit with at most eight ANDs confined to that trace has dimension at most 23, hence is contained in a hyperplane of the old trace that contains all required output directions. There are exactly 63 such hyperplanes. The quadratic relaxation misses required outputs in 60. The other three each stop at rank 22 under exact product closure and explicitly fail membership of at least one required output. This checks output membership, not merely whether the proposed internal span is filled. On the last cut each test exhausted 2,097,151 nonzero first factors modulo constants, solving for the second by GF(2) elimination. Keeping the same nine-product function space, changing the order or recombining even the lower products does not give 8 ANDs.

A competitive change needs a direction outside the old function span, external live wires, or a changed boundary contract. No new KMB, verified score improvement, main merge or Kaggle submission.

## Reproduce

In this directory use the pinned KMB and existing Python dependencies (NumPy and KickMix). Run:

```sh
g++ -O3 -std=c++17 polar.cpp -o polar
python csa_upper_exact.py > csa_upper_exact.json
g++ -O3 -std=c++17 first.cpp -o first
python csa_whole_trace.py
```

The second script writes csa_whole_trace.json. Original InvSqrt builder: Syed Asad Ali; see NOTICE and LICENSE. Both tests are local arithmetic results and do not claim an unrestricted circuit lower bound.
