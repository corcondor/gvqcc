"""Cross-check the published archive, receipts and diagnostic counts without running KickMix."""
from pathlib import Path
import json, io, math
from hashlib import sha256
from zipfile import ZipFile

if not __debug__:
    raise RuntimeError("Enable assertions")
here=Path(__file__).resolve().parent
def read(path):
    return json.loads((here/path).read_text())
def digest(b):
    return sha256(b).hexdigest()
def report(name):
    return read(f"records/C44_{name}.json")
s=report("summary")
e=report("exact")
d=report("domains")
f=report("default")
assert report("notebook")==f
assert s["arbitrary_35_bit_xor"]=="PASS" and s["all_histories"]
assert e["transitions"]==36570 and e["max_angle_width"]==128
assert f["verified_shots"]==78016 and f["resources"]["angles_toffoli_per_pass"]==4020
assert all(a["status"]=="PASS" for a in [e,d,f])
assert f["metrics"]["error_1"]<=.02 and f["metrics"]["error_2"]<=.02
assert f["metrics"]["E_gap"]>3.914898
p=405*f["lambda_eff"]
assert math.isclose(p*(6341+2*4020),s["score"],rel_tol=1e-13)
assert p*(6341+2*3013)<236000000<p*(6341+2*3014)
prev=here.parent/"chemistry-patterns-128q-20261230"/"Chemistry_C44_4020_128Q.zip"
archive=here/"Chemistry_C44_4020_128Q_refit.zip"
assert digest(archive.read_bytes())=="d937ccb5765279b684ed52a92f0ad1d6d2562a8367c93918eb135976dc8ecf78"
h=sha256()
with ZipFile(archive) as z:
    assert len(z.namelist())==16 and z.testzip() is None
    for i in range(15):
        b=z.read(f"angle_k_{i}.kmb")
        assert digest(b)==e["banks"][i]["sha256"]==d["banks"][i]["sha256"]
        h.update(b)
    npz=z.read("submission.npz")
    assert digest(npz)==s["npz_sha256"]==e["npz_sha256"]==d["npz_sha256"]
    with ZipFile(io.BytesIO(npz)) as v:
        for key in "U W H2_I H1_I Hsym_lower tree_edges".split():
            h.update(v.read(key+".npy"))
        if prev.exists():
            assert digest(prev.read_bytes())=="2536dcec364c9958cd8776e71adef4923fe0e7c4322f89e96aac5e52e14c7939"
            with ZipFile(prev) as parent, ZipFile(io.BytesIO(parent.read("submission.npz"))) as baseline:
                assert all(z.read(name)==parent.read(name) for name in z.namelist() if name.endswith(".kmb"))
                assert set(v.namelist())==set(baseline.namelist())
                assert {key for key in v.namelist() if v.read(key)!=baseline.read(key)}=={"W.npy","H2_I.npy"}
assert all(a["submission_sha256"]==h.hexdigest() for a in (e,d,f,s))
r=read("project/results.json")
assert r["linear_count"]==24*128**3
assert sum(t["remaining"] for t in r["by_upper"])==len(r["short_list"])==201
assert len(r["cycles"])==18 and len(r["additional_setwise"])==8
assert [row["key"] for row in r["not_excluded"]]==[[2,4,0,0,0]]
assert all(c["dual_mha"]>20.0001 and c["projection_mha"]>20.0001
           for c in r["cycles"]+r["additional_setwise"] if c["moved"])
assert len(read("repair/checked.json")["checks"])==17
assert read("angles/joint.json")["pairs"]["all_pairs"]==25805573
print("PASS",h.hexdigest(),s["score"],"parent compared" if prev.exists() else "parent ZIP not present")
