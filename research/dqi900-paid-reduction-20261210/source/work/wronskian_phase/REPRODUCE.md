# Reproduce the 900Q Wronskian phase circuits

Use Python 3.12 with NumPy and KickMix 1.0.0. Run these commands from the root of the extracted ZIP.

    python work/wronskian_phase/residues.py residues.json
    python work/wronskian_phase/native_phase.py replay
    python work/wronskian_phase/even_moments_phase.py replay
    lean -DwarningAsError=true work/wronskian_phase/WronskianPhase.lean

The matched Native checks use the generated three KMBs and a shared one-measurement probe.
The KMBs have named field-polynomial registers D, N or EvenMoments, and the classical
dual input Lambda. All field words use the binary basis modulo 0x1053.

To repeat the actual ordinary intermediate-state checks, supply the archived
seam_capture.zip from the previous physical seam audit. The code verifies
the SHA-256 of the captured state JSON inside that archive.

    python work/wronskian_phase/archived_native.py path/to/seam_capture.zip replay

The auxiliary tensor and archived-state gauge code retain their upstream Apache-2.0 notices.
