"""Strict audit of printed declarations; a successful Lean exit is required first."""
import argparse
import json
from pathlib import Path
import re
p=argparse.ArgumentParser();p.add_argument('log');p.add_argument('expected',type=int);a=p.parse_args()
s=Path(a.log).read_text(encoding='utf-8-sig')
rows=re.findall(r'depends on axioms: \[([^\]]*)\]',s)
assert len(rows)+s.count('does not depend on any axioms')==a.expected,s
for row in rows:
    assert {x.strip() for x in row.split(',') if x.strip()} <= {'propext','Classical.choice','Quot.sound'},row
assert 'error:' not in s and 'sorryAx' not in s,s
print(json.dumps(dict(audited_declarations=a.expected,forbidden_axioms=0)))
