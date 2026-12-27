# #680 continuation — whole-tape dead-store elimination and dense classical renaming

RESEARCH ONLY / NOT ADOPTED. Original builder: Syed Asad Ali (Kaggle syed3000). Preserve full upstream NOTICE and Apache-2.0 LICENSE.

Actual parent raw SHA256 6da361bb95250758dac539cedf2ae3d7e378a480b32e62d01239068f523044f4; candidate 46b36de6fd845dd8975619a9bddc06c538fe04fbaf89578da1de9fb3a9287faa. Compressed candidate SHA256 875aaa3f8e4938cdb97f564243a14ef0853f2b2a845e86ac2dea4beb456e83d3, 350929980 bytes. 900Q. Classical bits 1405026 -> 317079; operations 479694228 -> 479507824 (-186404); static paid unchanged 318457. 267868 interval bound from pre-DCE audit is NOT an emitted width.

Reverse may-liveness preserves public registers and active guard writes; conservatively restores killed live slots at IF joins; removes dead private classical STORE0/STORE1/XOR. All quantum and HMR instructions retained. Dense injection retains public bits 0..49139 and condition inversion flags. Final private classical contents are not compared.

Independent C++ full serialized tape replay, same inputs and seeds:
- 512 ordinary: both 315778.96484375 mean paid, 0 errors.
- 128 all-weight stress: both 315861.203125 mean paid, 70 union errors (68 value, 34 phase, 0 mask).
- 640 paired quantum/phase/mask differences 0; HMR unchanged.
- Panel SHA256 54049568f20cc520c410c5ffed5f439a2aa00d82a65dba9b6029dc336254f736.

Negative paid experiments on the actual tape: live symbolic product reuse 318457 gates, 0 saves; affine phase transport 5077 CCZ, 0 merges; affine CCX transport 311263 CCX, 0 merges; HMR differential debt 311263 CCX, 439 eligible measurement crossings, 0 complete retirements. Do not repeat these passes unchanged.

Rebuild: compile dce_compact.cpp with g++ -O3 -std=c++20 -I.. and run ./dce_compact exact_6da361bb.kmb compact.kmb. Full source and replay archive and actual compressed KMB are supplied separately in chat, not committed here. This is a resource reduction, NOT a new paid or official score record. Instruction count still exceeds 268435456; inherited stress errors remain. Native KickMix, official salts and Lean not run. No merge/submission.
