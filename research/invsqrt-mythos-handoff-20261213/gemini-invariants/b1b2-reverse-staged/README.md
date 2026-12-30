# B1+B2 reverse: exact staged tensor contraction closure (2026-12-14)

Research only. Original circuit builder Syed Asad Ali (Apache-2.0); preserve upstream NOTICE/LICENSE.

The newer competing Gemini B1+B2 candidate 05ce165096be21a3f80d7e106eb6595977730f99df17737ebc902c04f9072a36 (1419.3750 expected paid) has completed both 64-shot full-domain runs, as confirmed by the T3 execution log at activity position 2806: default 59637.23889747692, notebook 59637.24821459247; each 200540928 shots. These are the upstream results, not our verifier rerun. Do not add the overlapping 1419.8750 GPT patch.

Independent experiment uses the older exact parent be74d28cb413fa6fd5592fe9a413b1e9dd8a0ba54d965904b0b3c23709d42e8d, original reverse [13847,13967), 1357 care words extracted from all 3133452 legal inputs. The latest modified tape is not independently replayed here.

Fix p1 and allow arbitrary affine factors from the current span. T1=p2 XOR p6, T2=p3 XOR p7, T3=p4 XOR p8, T4=p5 XOR p9. The first three targets must be generated successively, with at most two parallel products per stage, followed by one product for T4 (total eight including p1). All previous generated directions may remain available. Each quadratic lift is enumerated modulo the reachable affine quotient. The sum of two products has alternating matrix rank <=4; rank-four lifts have their decomposing planes in their four-dimensional support.

Stage 1: 8 lifts, 1 rank-four, no rank-two; 10 distinct spans.
Stage 2: 5120 lifts, 10 rank-four, no rank-two; 100 distinct spans.
Stage 3: 3604480 lifts, 102 rank-four, no rank-two; 1012 distinct spans.
Stage 4: all 1012 spans, each 262143 first-factor lines, second factor solved by exact linear elimination. 265288716 lines, zero witnesses. Initial run interrupted at 757 complete cases; remaining 255 completed in eight shards. All case IDs verified present exactly once. No probabilistic equality tests.

Independent upper-only scan: 32768 lifts, only one rank-four lift, ten distinct two-product spans, no final product witness. Helper scan: 16353 sampled actual inputs, 19 additional live directions individually across three configurations, 12451802 factor directions; zero hits. This is not a universal helper bound.

This closes only the staged parallel pair model, even with free unlimited lifetime of the generated directions. It does NOT exclude serial products inside a pair, alternative p1, non-staged generation or the new 7-variable Q0 direct 6-product synthesis. No paid improvement, no new KMB, no score/official rerun. Full scripts and receipts: chat archive b1b2_reverse_staged_tensor_closure.zip. Next focus: general nonseparable (y1,Q0[0..2]) synthesis with sequential shared directions, not more permutations of the same paired carry model.