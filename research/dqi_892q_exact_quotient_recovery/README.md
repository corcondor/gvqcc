# 892Q raw-S exact quotient — NOT ADOPTED

Original builder Syed Asad Ali and upstream contributors, Apache-2.0; preserve upstream LICENSE and NOTICE. This branch contains a recovery patch and receipt, not the large binary archive or an adopted submission.

Supply `full_allflags_jmin0.kmb` from `GVQCC_DQI_892Q_FULL_GAP_REPAIR_RESEARCH.zip`. Run `python rebuild_exact.py full_allflags_jmin0.kmb candidate892.kmb`. Both the parent hash and the generated child hash are mandatory. The reconstruction was actually run and compared byte-for-byte with the previous candidate. It deletes exactly 12 unconditional CSWAPs (flag q864 and word pairs q12+i, q852+i). The previously verified conditional-coordinate identity is flag*(a xor b)=0 at these sites.

The prior independent KMB replay found 12 fewer executed paid per shot on 1024 ordinary paired shots, and no parent-child differences on the additional 512 stress shots, but 132 inherited phase errors in both. This is not Native KickMix or official evaluation. 892Q/407177.4473 remains worse than the latest 900Q/315887.8203 lineage at unchanged repetition factor. No score improvement, merge, promotion or Kaggle submission. Lean not executed.
