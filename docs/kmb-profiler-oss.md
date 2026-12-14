# KMB v2 profiler and regression tests

This tool inspects Kickmix KMB v2 file structure and reports instruction counts. It can read a raw KMB or a named ZIP member without expanding the circuit to KMX. It does not simulate a circuit, validate its mathematical behavior or relative phase, or compute a competition score.

## License scope

| File | Terms |
| --- | --- |
| `kmb_profile.py` | Apache-2.0, copyright 2026 corcondor |
| `test_kmb_profile.py` | Apache-2.0, copyright 2026 corcondor |
| `kmb_official_fixtures.json` | Four Qualtran example payloads (Google LLC, Apache-2.0). Their original terms and attribution are unchanged; the packaging adds names and provenance. See the root [NOTICE](../NOTICE.md) and the [retained upstream license](../third_party/Qualtran_Apache_2.0.txt). |

The [Apache-2.0 license copy](../licenses/kmb-profiler-Apache-2.0.txt) for the two Python files is not a repository-wide license. No other source, competition submission, KMB or ZIP artifact, verifier, research note, or third-party file is covered by this grant. Existing licenses and notices on other material are unchanged.

The fixture source is the [pinned Qualtran Kickmix binary-format specification](https://github.com/quantumlib/Qualtran/blob/f559b12af459e7e97e6c6c382434431c03b903c9/docs/kickmix/kickmix_binary_format.md). The hex payloads are unchanged; presentation whitespace was removed when packaging the examples.

## Run the standalone tests

Keep the two Python files and the fixture JSON in the same directory. No `pip install`, credentials, or competition inputs are required.

```sh
python -B -m unittest -v test_kmb_profile
python kmb_profile.py --help
```

When redistributing the tool together with the fixture, include the relevant license copy and preserve the applicable attribution in the root NOTICE.
