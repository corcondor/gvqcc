# Terminal carry collapse and inverse prefix absorption — research, not adopted

Original circuit builder Syed Asad Ali (Apache-2.0); preserve NOTICE/LICENSE. No KMB redistributed.

The user reported Gemini's 1419.3750 KMB (05ce165096be21a3...) and ongoing 64-shot certification. This is a competing B1+B2 patch, not additive to GPT 1419.8750. GPT 1cc9b275… passed both full-domain 1-shot native runs in the linked prior T3 session, not 64-shot.

Independent local capture used owner-provided **be74d28c… (1420.5000)**, not either latest modified KMB. All 3,133,452 inputs: 1357 distinct forward and reverse entrance words each; used scratch lines zero at 4394 and 13847. On original [4394,4477), exact s range [32,79], 12/16 terminal tuples. Weighted counts in little-endian h,c1,c2,a2 order: [0,0,288369,288728,753759,753670,241574,241275,252080,252178,28799,28792,2124,2104,0,0]. q23=1 XOR h*w and y4=h XOR w, w=1 XOR c1 XOR c2 XOR a2. No claim of latest modified KMB equivalence.

General terminal carry law for successive binary adders: C = bit1(h+T) = bit1(T) XOR h*bit0(T), where T sums addend and incoming carry bits. Two consecutive T values imply bit1(T) is affine in bit0(T); one product suffices for parity of outgoing carries. Unrestricted original two-stage exception: C=1 XOR h*(1 XOR c1 XOR c2 XOR a2) XOR (1 XOR c1 XOR c2)*(1 XOR c2 XOR a2). Last term vanishes on the twelve reached tuples. Physical liveness and phase conditions remain essential.

New exact four-AND coefficient witness for F-2 mod32, F=f+q0. See verify_arithmetic.py. All 64 input words, rank4, proven minimum for this coefficient function; not a full adder or inverse paid saving. F+2 also has a 4-AND witness in local archive. Offset carry may be ternary.

Inverse prefix absorption: H=2^k*Hhi+r, t=(r-F) mod2^k, T_k=floor((F+2^k-1-r)/2^k). H-F mod32=t+2^k*((Hhi-T_k) mod2^(5-k)). k=2 has 175/256 projected care words from old parent, joint five outputs degrees [1,2,4,5,5], affine quotient rank4. A <=6-product joint low-output / coefficient generator plus two upper carry products would yield <=8 data products before cleanup vs 9 current reverse. No such physical witness yet. k=1,3,4 max degree6. Exact receipts, capture and extended solver scripts provided in conversation archive b1b2_carry_collapse_research.zip. No new native verification or score improvement.

References: PR #688 B1+B2 patch and Gemini latest report; PR #155 majority/HMR transport. No main merge/submission.