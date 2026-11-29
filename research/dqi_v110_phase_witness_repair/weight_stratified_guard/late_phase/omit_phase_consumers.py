"""Build research-only deletions from the pinned tape's late coin use trace."""
import argparse
import hashlib
from pathlib import Path

SHA = 'a6dfafe8ec823e7aaf02e652fb47c45f8278224f0f23fddfc8d284a1bbf396f9'
def main():
    p = argparse.ArgumentParser()
    p.add_argument('tape',type=Path)
    p.add_argument('consumer_trace',type=Path)
    p.add_argument('outdir',type=Path)
    a = p.parse_args()
    with a.tape.open('rb') as f:
        assert hashlib.file_digest(f,'sha256').hexdigest()==SHA
    a.outdir.mkdir(parents=True,exist_ok=True)
    coords = []
    for line in a.consumer_trace.read_text().splitlines():
        fields = line.split()
        if fields[0] == 'reader' and fields[2] in ('160','144','128'):
            i = int(fields[1]); coords.append(i)
            assert fields[-1] == '49140'
            (a.outdir / f'unsupported_phase_{i}.patch').write_text(f'{i} {i+1} 0 795683\n')
    assert len(coords)==len(set(coords))==41
if __name__=='__main__':
    main()
