"""Resource-only comparison. No infeasible fit is scored as a submission."""
import json
from pathlib import Path
from dfthcsos.verify import heuristic_costs

root = Path(__file__).resolve().parent
load = lambda p: json.loads((root / p).read_text())
base = load('../records/A9G3_default.json')
spec = load('../fit/spectral.json')
feedback = load('feedback44.json')
assert feedback['official_status'] == 'FAIL' and feedback['e2_mha'] > 20
assert feedback['accepted_circuit_changes'] == feedback['angle_word_changes'] == 0
assert base['status'] == 'PASS'
resources = base['resources']
paid = resources['angles_toffoli_per_pass']
result = {}
for c in range(40,46):
    h = heuristic_costs(76,9,127,c,7)
    q = (h['persistent_qubits'] + resources['angles_persistent_qubits']
         + max(h['temporary_qubits'],resources['angles_temporary_qubits']))
    t = h['toffoli'] + 2*paid
    scale = t*q
    if c == 45:
        assert q == base['num_qubits'] and t == base['toffoli_count']
        assert abs(scale * base['lambda_eff'] - base['score']) < 1.e-6
    result[c] = dict(heuristic=h['toffoli'], total_qubits=q, toffoli=t,
                     required_lambda_eff_strict_upper=236000000/scale,
                     fixed_angles_cost_floor=spec['lambda_eff_floor']*scale,
                     hypothetical_at_A9G3_lambda_eff=base['lambda_eff']*scale)
print(json.dumps(result,indent=2))
