"""Export anchor tables for an independent search. No input needed beyond parent/."""
import argparse
import subprocess
from pathlib import Path
from prep import get, raw, bitver


def make_labels(k, alternate=False):
    s, f = get(k)
    path = s.export()
    prefix = s.file()
    suffix = '.alt' if alternate else ''
    with path.open('rb') as inp, Path(prefix+suffix+'.out').open('wb') as out:
        subprocess.run(['./gamma', '12' if alternate else '0'],
                       stdin=inp, stdout=out, check=True)
    if alternate:
        return
    gammas, fibers = raw(s)
    assert gammas == [0]
    Z = fibers[0]
    with open(f'p{k}.in', 'w') as out:
        print(len(f.reg), s.n, len(Z), file=out)
        for x, j in f.reg.items():
            print(x, len(j), *j, file=out)
        print(*f.π, file=out)
        print(*f.A, file=out)
        print(*[bitver(f.HH, y) for y in range(77)], file=out)
        print(*[bitver(f.G, y) for y in range(77)], file=out)
        for y, vals in Z.items():
            print(y, len(vals), *vals, file=out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('bank', type=int)
    parser.add_argument('--alternate', action='store_true')
    args = parser.parse_args()
    make_labels(args.bank, args.alternate)
