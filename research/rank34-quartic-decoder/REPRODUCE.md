# Reproduce the component tests

Copy fixed.bin from the original GVQCC_rank34_quartic_RESEARCH_NOT_ADOPTED.zip into this directory. Check its hash against SHA256SUMS.archive.txt. Build and generate the component KMBs with GNU C++20:

```sh
g++ -O3 -std=c++20 quartic_decoder.cpp -o quartic_decoder
./quartic_decoder fixed.bin heads.bin moduli.txt
g++ -O3 -std=c++20 quartic_physical.cpp -o quartic_physical
./quartic_physical moduli.txt raw_to_crt.kmb crt_to_raw.kmb multiply48.kmb
python test_physical.py
```

Requires NumPy. test_physical.py imports the KMB replay helpers from verify_physical.py; do not run the latter's legacy standalone main as a quartic test. The original SHA256SUMS file is archived here under SHA256SUMS.archive.txt; the Git snapshot README is edited and the binary inputs and KMBs are omitted. Recorded results are from the original independent CPU experiments, not a new Native KickMix or official evaluation. This remains component research, not a complete DQI circuit.
