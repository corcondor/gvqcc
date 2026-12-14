# InvSqrt: Gemini b326 report (2026-12-14)

Gemini (reported by corcondor) generated this 36Q, 33-general-rotation circuit.
Scope of this publication: the certified KMB and its three evidence summaries only.
The source archive's machine-specific scripts and the second, non-dual-certified
binary are not included here. Existing upstream attribution and license notices
are unchanged; this publication does not add a new license.

- Circuit SHA-256: 1574bb7775ca6145ee8d583a80441c1bde3f9203f48de5432779497be9c4012c
- Expected paid: 1,419.0000; mean T: 5.00; expected score cost: 59,619.268456.
- Public verifier local results: default 59,619.26630018247; notebook 59,619.265910366776.
  Each receipt reports PASS for 200,540,928 shots, worst x=716, and matches this SHA.
- The retained symbolic report comes from Gemini's run. At import, the ZIP CRC,
  SHA manifest, KMB and receipt identities were checked; shots were not rerun.
- 0.125 paid lower than its direct parent b45fd4e0...: delay measurement b325
  so a quadratic expression for the line measured by b326 remains available,
  correct its phase with Z/CZ, and remove b326 from the inverse selector.
  This increases the chance of the early-HMR branch from 1/4 to 1/2.
- Do not add this reduction to Astra f739cd0a...: that circuit already includes
  the corresponding b326 optimization along with separate changes. Compare
  complete circuits, each against its own verifier receipts.
- No Kaggle submission was made in this handoff.

Suggested follow-up: re-index C09–C12 against this circuit, then explore
suffix-output capture and joint measurement cleanup. Eliminate only old
internal values not needed by the suffix; validate data and all formal
measurement phase histories before a new two-salt run.
