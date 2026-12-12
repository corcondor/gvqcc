# 条件付き3次修正どうしの併合: 線形部分の張る3次元空間が2次元以上共有され、同時刻に両方生きていれば 1.0→0.75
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
NOC=~1
def live_ok(L,st):
    vs=[x&NOC for x in st]
    r=rank(vs); return rank(vs+L)==r
cnt=0
for i,(n1,F1,c1,w1,_) in enumerate(fix):
    l1=[x&NOC for x in F1]
    for (n2,F2,c2,w2,_) in fix[i+1:]:
        l2=[x&NOC for x in F2]
        if rank(l1+l2)>4: continue
        # 共有次元 = 3+3-rank
        if 6-rank(l1+l2)<2: continue
        # n2の直前と直後どちらかで両方生きているか
        ok=[t for t in (n2,n2+1) if live_ok(l1+l2,SNAP[t])]
        print('pair',n1,rows[n1],'|',n2,rows[n2],'shared',6-rank(l1+l2),'alive',ok,w1,w2); cnt+=1
print('pairs',cnt)
