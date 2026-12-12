"""Exact Fredkin decomposition control. InvSqrt original builder Syed Asad Ali."""
from build import *
def no_cswap():
    f=Path('combined36.kmb')
    assert hashlib.sha256(f.read_bytes()).hexdigest()=='8c437657f3ddb48704bf250b04b6117c04e3d7820bfb387de9c9177b83dfa5df'
    r=str(kickmix.Circuit.from_file(str(f))).splitlines()
    out=[]
    for z in r:
        if not z.startswith('CSWAP '):
            out.append(z)
            continue
        fields=z.split()
        _,c,x,y=fields[:4]
        end=' '.join(['']+fields[4:])
        out.extend([f'CX {x} {y}'+end, f'CCX {c} {y} {x}'+end, f'CX {x} {y}'+end])
    for s in range(8):
        c,x,y=s>>2,(s>>1)&1,s&1
        target=(y,x) if c else (x,y)
        y^=x
        x^=y&c
        y^=x
        assert (x,y)==target
    assert len(out)-len(r)==108
    g=Path('no_cswap36.kmb')
    kickmix.Circuit('\n'.join(out)+'\n').to_file(str(g),format='kmb')
    a=cost(read(f.read_bytes())[2])
    b=cost(read(g.read_bytes())[2])
    assert '50' not in b and a['50']=='54' and a['paid']==b['paid']
    print(json.dumps(dict(sha256=hashlib.sha256(g.read_bytes()).hexdigest(),cost=b),indent=2))
if __name__=='__main__':no_cswap()
