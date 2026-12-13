# Source preservation and scope
Original supplied Gemini archive SHA256 6b5f6a14c841b5c31eb09c741d9e6db568e0059f360cf330b31201e9cdf5eb2b. Original ChatGPT audit archive SHA256 4904bf7150871e35294205d1dd8f8906ac920451b86d88859d693b00cdd178ab.
Both zip containers themselves were not transferred. ChatGPT audit members are expanded. Original binary is copied by its exact existing Git blob (5f53c68ce8fa503788ee1f10a0195e22ec0677ce) into gemini/invsqrt36_1420_5000.kmb. Gemini summary receipts are transcribed from the attached JSON (not newly run official results). Source member inventory below records hashes of local original bytes even when absent from GitHub.

|Original Gemini member|SHA256|Preservation|
|---|---|---|
|invsqrt36_1420_5000.kmb|be74d28cb413fa6fd5592fe9a413b1e9dd8a0ba54d965904b0b3c23709d42e8d|exact blob|
|receipts/symbolic_and_cost_audit.json|a50aee130cb0c444cc2a1d039e54ec166c763d2b04afcae3643d2268910f56a6|exact original JSON|
|receipts/default64.json|e9dbd77e292a51efece31a4ec2bcfaa1ed21572217c3220afedea9f0c8c0b518|exact original JSON|
|receipts/notebook64.json|4b9cba76ff345d719312efb2d9ecca40570277e209c7a3c29e4f00aacbee58d3|exact original JSON|
|receipts/default-chunks.jsonl|878007e67713ffc393e62264c8d40da93022d7f3087b681db10469ad6c5c04ff|not transferred|
|receipts/notebook-chunks.jsonl|4d21b9910812043b824285ddbad415bf3ec59ce5664bccef79f78e605037ddf1|not transferred|
|scripts/build_patch_13527.py|c04999fb2ee71ddc0ca94ee31b7e442eddeb842153aaf8ddcbc7ab0586a5619b|not transferred|
|scripts/certify_1420_5000.py|2721969aa9ca9a1556c5095b32c32ab15a040fe5df45390f7c01f901c67a5ee7|not transferred|
|proofs_13527/solve_G6_fast.cpp|4ffa707085f188ee696877b86b87eb60c7030b16d76d216e11709fa43c27a352|exact source at proofs_13527/solve_G6_fast.cpp|
|proofs_13527/solve_G6_4and.cpp|ff66e97dcf336d8811f0433d142bfbb25ce9489eac208098779701e7f1c9aa3f|not transferred|
|proofs_13527/dump_G6_4and.cpp|ea9191e492858b13c6b4e48d875fc5959988f1b1768c48aeccdb4e9de08658f8|not transferred|
|proofs_13527/spec_G6.h|02e82cb0d5e61765bacdb4af1bddbd65a9f7bcda354718420be40cf744aaa563|same header at root proofs_13527/|
|proofs_prefix/solve_4834_3and.cpp|2f87ac48d8e48ed7cc1725a3b6e829f8316adba18bebb13673844b98862046b7|not transferred|
|proofs_prefix/fast_6301_5ccx.cpp|ec9cb90bf5dec2f6f775eba134aa7755b02df597b36081a64696f1f9c6ca1527|not transferred|

Original ChatGPT certificate SHA256 3a2bc9630fb7011a50de2bfaa988e0597461a040dd7f4ecce1179343e7b82ae5; receipt SHA256 8ec6a74b0471e543f93a5733a40a7dcacc468a9700f2de1d0972af320ce364b6.
Original ChatGPT audit members: README.txt, audit.py, audit.json, graph_exhaust.cpp/.txt, joint_exhaust.cpp/.txt, degree4.h, proofs_13527/spec_G6.h.

GitHub tree readback verified exact Git blob hashes of all nine original ChatGPT audit members, certificate and receipt, Gemini KMB and all three JSON receipts. The original fast solver was likewise stored by exact Git blob hash. Remaining original archive members explicitly marked not transferred.
