# 各時点で「他のワイヤの線形結合で書ける（=CXだけで0にできる）ワイヤ」があるか
s=open('/home/claude/b1/s/absorb.py').read(); s=s[:s.index("print('vars'")]
s=s.replace("KMB=sys.argv[1]; W=sys.argv[2]","KMB='data/parent.kmb'; W='/tmp/b1_w19.json'")
s=s.replace("for n in range(H,len(rows)):\n","SNAP={}\nfor n in range(H,len(rows)):\n    SNAP[n]=f[:]\n",1)
exec(s)
def rank(vs):
    b=[]
    for v in vs:
        for p,bv in b:
            if v>>p&1: v^=bv
        if v: b.append((v.bit_length()-1,v))
    return len(b)
import sys
lo,hi=int(sys.argv[1]),int(sys.argv[2])
out=[]
for n in range(lo,hi):
    st=SNAP[n]; nz=[i for i in range(NQ) if st[i]&~1]
    r=rank([st[i]&~1 for i in nz])
    zero=sum(1 for i in range(NQ) if st[i]==0)
    out.append((n,len(nz),r,zero))
import collections
c=collections.Counter((z+ (len_nz-r)) for n,len_nz,r,z in out)
print('free-able wires (zero + linearly dependent) histogram',sorted(c.items()))
for n,lnz,r,z in out:
    if z==0 and lnz>r: print('dep at',n,rows[n],lnz-r); 
