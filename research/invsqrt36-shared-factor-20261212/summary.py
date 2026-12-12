from expected import count
from pathlib import Path
import hashlib,json
for root,path in [("combined_","combined36.kmb"),("joint_","joint36.kmb"),("","rank36.kmb")]:
 for salt in ["default","notebook"]:
  f=root+salt+("" if root=="joint_" else "64")+".json"
  r=json.loads(Path(f).read_text())
  assert r["status"]=="PASS" and r["verified_shots"]==3133452*64
  assert r["circuit_sha256"]==hashlib.sha256(Path(path).read_bytes()).hexdigest()
  assert r["worst_x"]==716 and r["num_qubits"]==36 and r["rotation_count"]==33
  print(path,salt,r["score"],r["reaction_depth"])
assert count("combined36.kmb")["mean_paid"]-count("rank36.kmb")["mean_paid"]==1/16
