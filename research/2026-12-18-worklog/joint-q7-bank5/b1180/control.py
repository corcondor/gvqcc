"""A positive control for the two quotient filters."""
from itertools import product
from functools import reduce
from operator import or_, xor
from pathlib import Path
import subprocess
import sys
import tempfile

def bits(v):
    return [1 << i for i in range(10) if v >> i & 1]

def control(search, path):
    rows = Path(path).read_text().splitlines()
    q = dict(tuple(map(int, row.split())) for row in rows[1:])
    def poly(*factors):
        return reduce(xor, (q.get(reduce(or_, choices), 0)
                            for choices in product(*map(bits, factors))))
    a,b,c,d,e = 177,544,2,64,128
    h = poly(a,b,c,d,e) ^ poly(35,c,d,e) ^ poly(a,b,43,120)
    rows[0] = f'71 {h}'
    data = '\n'.join(rows) + '\n'
    with tempfile.TemporaryDirectory() as tmp:
        f = Path(tmp) / 'control.txt'
        first = subprocess.run([search,'planes',str(a),str(b)], input=data,
                               text=True, capture_output=True, check=True)
        f.write_text(first.stdout)
        second = subprocess.run([search,'check',str(f)], input=data,
                                text=True, capture_output=True, check=True)
        if not any(tuple(map(int,r.split()[:5])) == (a,b,c,d,e)
                   for r in second.stdout.splitlines()):
            raise ValueError('Injected control did not pass')
    print('PASS synthetic control',a,b,c,d,e)

if __name__ == '__main__':
    control(sys.argv[1],sys.argv[2])
