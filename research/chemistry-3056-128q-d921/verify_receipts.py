"""Check the published archive against the stored exact and official receipts."""
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

root = Path(__file__).resolve().parent
digest = lambda b: hashlib.sha256(b).hexdigest()

def check(condition, message):
    if not condition:
        raise ValueError(message)

def receipt(kind):
    return json.loads((root / 'results' / f'best_{kind}.json').read_text())

a, b, c = (receipt(x) for x in ('exact', 'default', 'notebook'))
p = root / 'Chemistry_3056_128Q.zip'
check(digest(p.read_bytes()) == 'dfd390f3c25ae4cd762119980b54cf6a27ab11c96b30235212eb5a87ea454808',
      'submitted ZIP digest mismatch')
with ZipFile(p) as z:
    bank_names = [f'angle_k_{i}.kmb' for i in range(15)]
    check(sorted(z.namelist()) == sorted(bank_names + ['submission.npz']), 'unexpected ZIP files')
    check(z.testzip() is None, 'ZIP CRC test failed')
    for x in a['banks']:
        check(digest(z.read(bank_names[x['bank']])) == x['sha256'], f"bank {x['bank']} mismatch")
    pz = z.read('submission.npz')
    check(digest(pz) == a['npz_sha256'], 'NPZ mismatch')
    with ZipFile(io.BytesIO(pz)) as n:
        cells = ['U', 'W', 'H2_I', 'H1_I', 'Hsym_lower', 'tree_edges']
        sha = digest(b''.join(z.read(f) for f in bank_names) +
                     b''.join(n.read(f + '.npy') for f in cells))
check(all(x['status'] == 'PASS' and x['submission_sha256'] == sha for x in (a, b, c)),
      'receipt SHA/status mismatch')
check(a['decimal_paid'] == 3056 and a['max_angle_width'] == 128 and
      a['transitions'] == 36570 and a['all_histories'], 'exact receipt metadata mismatch')
check(all(x['verified_shots'] == 78016 and x['score'] == 237901775.35106415
          for x in (b, c)), 'official receipt metadata mismatch')
print(f'PASS: 16 files, 3 receipts; submission SHA-256 {sha}')
