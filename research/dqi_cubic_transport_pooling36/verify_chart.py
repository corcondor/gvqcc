from random import Random
MOD=0x1053; G1=1301; G0=2602; N=70

def mul(a,b):
    r=0
    while b:
        if b&1:r^=a
        a<<=1
        if a&4096:a^=MOD
        b>>=1
    return r

def chart(s):
    s=list(s)
    for j in range(N-1,1,-1):
        s[j]^=mul(G1,s[j-1])^mul(G0,s[j-2])
    for j in range(N-1,2,-1):
        s[j]^=s[j-1]
    return s

def inverse(s):
    s=list(s)
    for j in range(3,N):
        s[j]^=s[j-1]
    for j in range(2,N):
        s[j]^=mul(G1,s[j-1])^mul(G0,s[j-2])
    return s

def cubic(seed):
    s=list(seed)
    for j in range(3,N):
        s.append(mul(G1^1,s[j-1])^mul(G0^G1,s[j-2])^mul(G0,s[j-3]))
    return s

for i in range(840):
    s=[0]*N;s[i//12]=1<<(i%12)
    c=chart(s)
    assert inverse(c)==s
    for j in range(3,N):
        assert c[j]==s[j]^mul(G1^1,s[j-1])^mul(G0^G1,s[j-2])^mul(G0,s[j-3])
for i in range(36):
    s=[0]*3;s[i//12]=1<<(i%12);c=chart(cubic(s))
    assert not any(c[3:]);assert c[:2]==s[:2]
    assert c[2]==s[2]^mul(G1,s[1])^mul(G0,s[0])
    assert any(c[:3])
rng=Random(20261129)
for i in range(1024):
    s=[rng.randrange(4096) for _ in range(N)]
    assert inverse(chart(s))==s
    a=[rng.randrange(4096) for _ in range(3)]
    assert chart(cubic(a))==a[:2]+[a[2]^mul(G1,a[1])^mul(G0,a[0])]+[0]*67
n=68*sum(mul(c,1<<i).bit_count() for c in (G1,G0) for i in range(12))+67*12
assert n==9032
print("PASS 840 inverse and polynomial basis checks, 36 ghost basis checks, 1024 random inverse and cubic checks")
print("chart CX",n)
