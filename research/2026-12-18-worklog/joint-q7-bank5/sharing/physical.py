"""Allow the physical carry slots and denominator taps as free inputs."""
from shared import *
physical=[]
q,P=evaluate(Path(sys.argv[1]),physical)
assert len(physical)==4
x=sum(unpack(q[j])<<i for i,j in enumerate(D+Y))
y=unpack(q[7])
extras=physical+[P[21050],P[21346],P[21381]]
assert len(extras)==7
all_rows=np.unique(x*2+y+sum(unpack(u)<<(15+i) for i,u in enumerate(extras)))
print('all reached rows',len(all_rows),flush=True)
for n in (2,3,4,5):
    v=all_rows%32768
    for j,k in enumerate(list(range(n))+[5,6]):
        v=v+(((all_rows>>(15+k))&1)<<(15+j))
    table=np.unique(v)
    data=''.join(f'{z>>1} {z&1}\n' for z in table.tolist()).encode()
    p=subprocess.run(['./span',str(16+n),'7'],input=data,capture_output=True,check=True)
    print('extra slots',n,'+ two S-only taps')
    print(*p.stdout.decode().splitlines()[-2:],sep='\n',flush=True)
