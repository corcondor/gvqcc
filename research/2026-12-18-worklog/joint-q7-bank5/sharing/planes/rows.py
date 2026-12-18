"""Eliminate free columns. Each remaining row is one necessary XOR equation."""
import numpy as np

Q=np.fromfile('tall.dat',dtype=[('idx','<u4'),('v','u1',192)])
target=int.from_bytes(open('dall.dat','rb').read(192),'little')
groups=[[] for _ in range(1024)]
for t,v in zip(Q['idx'],Q['v']):
    if (int(t)>>14).bit_count()<=2:
        groups[int(t)>>14].append((int(t)&16383,int.from_bytes(v,'little')))

def equations(name,limit):
    pivots={}
    for i,group in enumerate(groups):
        if i.bit_count()>limit:continue
        for _,v in group:
            while v:
                j=v.bit_length()-1
                if j not in pivots:pivots[j]=v;break
                v^=pivots[j]
    def project(v):
        a=0
        while v:
            j=v.bit_length()-1
            if j in pivots:v^=pivots[j]
            else:a|=1<<j;v^=1<<j
        return a
    h=project(target)
    rows={}
    for t,v in zip(Q['idx'],Q['v']):
        if not (limit<(int(t)>>14).bit_count()<=2):continue
        x=project(int.from_bytes(v,'little'))
        while x:
            bit=x&-x
            rows.setdefault(bit.bit_length()-1,[]).append(int(t))
            x^=bit
    assert h&~sum(1<<i for i in rows)==0
    print(name,'free rank',len(pivots),'active equations',len(rows))
    with open(name,'w') as out:
        for i in sorted(rows,key=lambda i:len(rows[i])):
            print(h>>i&1,len(rows[i]),*rows[i],file=out)
equations('psmall.txt',1)
equations('pfull.txt',0)
