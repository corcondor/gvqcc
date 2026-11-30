"""Independent receipt-level rank/count audit; no private data in repo.
Use the companion archive's row_lift.py to recompute concrete matrices.
"""
import json, pathlib, sys
p=pathlib.Path(sys.argv[1])
for mode in ("legal","strict"):
    rows=json.loads((p/f"row_lift_{mode}.json").read_text())
    assert len(rows)==10
    for bank in rows:
        complete=[r for r in bank["row_ranks"] if r["hi"]<76]
        assert len(complete)==76
        assert all(r["rank"]==2*bank["terms"] and r["kernel"]==0 for r in complete)
        assert not bank["delete_survivors"] and bank["flip_survivors"]==0
for mode,paid,ops in (("equal",3262,482610),("plus",3263,483023)):
    d=p/f"physical_{mode}"
    r=json.loads((d/"verification.json").read_text())
    assert r["pass_all"] and r["qubits"]==128
    assert r["paid_toffoli_per_pass"]==paid and r["instructions_per_pass"]==ops
    assert r["transitions"]==36570 and r["phase_address_checks"]==3671628
    s=json.loads((d/"relative_verify.json").read_text())["rows"]
    assert len(s)==10 and all(x["relative_value_equal"] and x["new_nonzero_phase_coefficients"]==0 and x["arbitrary_tag_value_mismatches_candidate"]==37789 for x in s)
print("Receipt-level checks PASS. This is not a fresh KMB or matrix replay.")
