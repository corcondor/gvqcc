from joint import unand,fan
def lut(c,addr,d,w,tab,coin,compress):
    split=len(addr)-4
    assert 2<=split<=5
    def mask(p,m):
        fan(c,p,[q for k,q in enumerate(d) if m>>k&1])
    def fork(p,q,m):
        ts=[v for k,v in enumerate(d) if m>>k&1]
        if ts:
            f=ts[0];fan(c,f,ts[1:]);c.ccx(p,q,f);fan(c,f,ts[1:])
    def down(n,p,i):
        a=addr[n]
        if n==len(addr)-1:
            u,v=tab[2*i:2*i+2]
            if compress:mask(p,u);fork(p,a,u^v)
            else:
                c.x(a);fork(p,a,u);c.x(a);fork(p,a,v)
            return
        t=w[n-split]
        c.x(a);c.ccx(p,a,t);down(n+1,t,2*i);unand(c,p,a,t,coin);c.x(a)
        c.ccx(p,a,t);down(n+1,t,2*i+1);unand(c,p,a,t,coin)
    for b in range(1<<split):
        neg=[a for k,a in enumerate(addr[:split]) if not (b>>(split-k-1))&1]
        for a in neg:c.x(a)
        chain=[];p=addr[0]
        for n,a in enumerate(addr[1:split]):
            t=w[-1] if n==split-2 else w[n]
            c.ccx(p,a,t);chain.append((p,a,t));p=t
        for a,b0,t in reversed(chain[:-1]):unand(c,a,b0,t,coin)
        down(split,w[-1],b)
        for a,b0,t in chain[:-1]:c.ccx(a,b0,t)
        for a,b0,t in reversed(chain):unand(c,a,b0,t,coin)
        for a in neg:c.x(a)

