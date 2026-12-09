# Physical short-path Mobius lookup, NOT ADOPTED

The existing f8108a0e tape was recovered and its uncompressed SHA verified. Rebuilding the original rank34 short path reproduced exactly 2abc4bb871ce5c1ddf97d0ea63971e613e138728b83a52e0671f196ea409384e (889Q, 179493552 ops). The new 7+5 lookup is physically spliced into the same full tape.

New raw SHA-256: da44e5600d2cc79fc386edea3e1a991177b4c54167232841742fe8646ae38cec
Compressed SHA-256: 51588d04d2cab79f448236384d661b8a3d2cda79f3ccd3f2b16934782c9bb4da
209429625 compressed bytes; 889Q, 269632 classical bits, 179321490 ops.
Short-path paid 8394 -> 8060 (-334 per short invocation).

Use a 7-bit one-hot low selector and 5-bit high-address subset-Mobius transform of the public mask. Apply dual multiplication by inverse address to public table first. For each high subset H the transformed coefficient is XOR over B subset H; polynomial evaluation uses the high-bit monomial times the original validity flag. Remove the last AND of each low one-hot expansion using the sum-one identity. Reverse all quantum operations and clear the additional classical table.

Independent C++ bit-packed physical KMB interpreter (NOT stock KickMix):
- paired 512 shots (256 distribution, 128 all-weight random, 128 chart): 288327.5625 -> 288280.59375 paid; 26 -> 26 phase errors; 0 syndrome, ancilla, public mask errors; 0 phase mismatches; new private bits zero. Common private-bit fingerprints identical. Panel SHA bb9a6f5fcd7adbc2f4aa809d2601c34ff803abd3d5bae0d340dc0653d8350992.
- candidate-SHA-derived default first 256: 290825.6328125 paid, 17 phase errors.
- candidate-SHA-derived notebook-verification first 256: 287001.7734375 paid, 22 phase errors.
- latter use official input-generation seed scheme, but independent mt19937_64 measurement coins, not official verification.

Stock CPython 3.12 KickMix wheel cannot import under available Python 3.13 (_PyThreadState_UncheckedGet missing). No official two-salt 102400-shot result or Lean result claimed. This is a local phase-lookup optimization in a full tape, NOT a general unknown-support decoder. Existing errors remain; no score update, no submission, adoption or merge. Full compressed KMB and tested reproduction sources/receipts were generated as separate downloadable session artifacts.
