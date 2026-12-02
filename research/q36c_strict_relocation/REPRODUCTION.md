# q36c relocation reproduction

The [#532 relocation](https://github.com/corcondor/gvqcc/pull/532) targets HMR instruction 123179212 on qubit 78, classical bit 49183. The [#533 strict replay](https://github.com/corcondor/gvqcc/actions/runs/46720047246) records the following SHA-256 identities and instruction counts.

| Tape | SHA-256 | Qubits | Instructions |
| --- | --- | ---: | ---: |
| q36c | `3fb3bafb43fe78f55c2d3f8b8ca996dd20738f177992cef3fca227b481ffcc0f` | 900 | 132046043 |
| Rejected relocation | `3e95336a66bf9e1f54c9c0d8dbb58e029511fa80d48807747d0ba0374cda6d32` | 900 | 132008026 |

The pinned public archive contains the donor as `dqi_3fb3bafb.kmb.xz`. The preparation script verifies the decoded bytes before accepting them.

```sh
mkdir -p work
curl -fL 'https://www.kaggle.com/api/v1/datasets/download/konradbhopenottaken/qcc-light-mu-selector-dqi?datasetVersionNumber=3' -o work/public.zip
python -m pip install numpy==2.3.5
python research/q36c_strict_relocation/prepare.py work/public.zip work
```

For compilation, patching and the shared-history replay, follow the [pinned #533 workflow](https://github.com/corcondor/gvqcc/blob/7857555b250d74a5b8d301f6f710fc974fa453e5/.github/workflows/q36c-strict-relocation.yml). Its log bundle contains the patch, hashes and six paired replay panels. In the two random-history panels, rejected-child mean paid was 315900.665 and 315906.805, averaging 315903.735 across the equally sized panels. With the target coin forced to one, raw phase differed in 144 and 145 of 4096 shots. Raw quantum and registered external classical outputs agreed in both panels.

The [#541 multicut run](https://github.com/corcondor/gvqcc/actions/runs/46728365329) found 865 phase differences in 24576 shots, then reported `NO_FIT` with 11538 columns and training rank 4418. It produced no repair plan. Lean 4.35.0 passed the local identities, while full-tape replay did not pass. [#559](https://github.com/corcondor/gvqcc/pull/559) records two fixed witnesses, at batch 1 lane 0 and batch 7 lane 821 with seed 72509013 and target coin one.

This reproduction covers the rejected candidate. It provides no repaired KMB or official score.
