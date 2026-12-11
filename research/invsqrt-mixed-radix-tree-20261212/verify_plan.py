"""Check all measured branches, exact target and the predicted phase vector."""
from pathlib import Path
import audit34, json
plan=json.loads(Path('winner.plan.json').read_text())
result=audit34.verify(Path('invsqrt.kmb'))
assert result['phase_sha256']==plan['summary']['expected_phase_sha256']
assert result['sha256']==json.loads(Path('receipts/dp54.json').read_text())['circuit_sha256']
print(json.dumps(result,indent=2))
