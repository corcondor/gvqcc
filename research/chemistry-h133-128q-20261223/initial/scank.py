from mat import *
Z=[Z67,Z45]
def pools(line):
    s,rnd,side,z,c,*a=map(int,line.split())
    P=[apply(Z[j//11],v)for j,v in enumerate(a[6:])]
    assert rank(P)==22 and not any((p&r).bit_count()&1 for p in P for r in diffs)
    pt=[eval_p(P,i)for i in range(128)]
    G=[]
    for u in U:
        for v in range(1,128):
            if v&7 and v<(v^u):
                G.extend((u,v,t)for t in orth(pt[u]+pt[v],30))
    assert len(G)==sum(a[:6])
    return s,P,pt,G

def lift(G):return [tensor(p,t)for p,q,t in G],[tensor(q&7,t)for p,q,t in G]
def test(line,n):
    sd,P,pt,G=pools(line)
    rng=random.Random(sd*54321+n)
    X,Y=lift(G)
    I=intersection(X,Y)
    log(n,sd,len(G),rank(X),rank(Y),len(I))
    if len(I)<90:return
    for sh in range(500):
        rng.shuffle(G)
        G.sort(key=lambda c:(bool(pt2L7(c[1])&8),bool((pt2L7(c[0])|pt2L7(c[1]))&16)))
        X,Y=lift(G);I=intersection(X,Y)
        if len(I)<90:continue
        gates=complete([G[i]for i in I],pt,rng)
        if not gates:continue
        rng.shuffle(gates)
        gates.sort(key=lambda c:(bool(pt2L7(c[1])&8),bool((pt2L7(c[0])|pt2L7(c[1]))&16)))
        xy=sum(not (pt2L7(q)&8)for p,q,t in gates)
        xyz=sum(not ((pt2L7(q)|pt2L7(p))&24)for p,q,t in gates)
        if sh==0:log('defer',xy,xyz)
        if xy<36:continue
        BW=bs([tensor(w,t)for p,q,t in gates for w in (p,q)])
        mod.sd=sd;mod.sh=sh
        D=specialize(gates,BW)
        if D:
            D.update(P=P,line=line.strip(),serial=n)
            log('solved',n,sd,sh,D['rk_r'],xy,xyz)
            verify(D)
            return D
    log(n,counts)
if __name__=='__main__':
    args=sys.argv[3:]
    cert=SCR/f'bank{BANK}.json'
    if args==['--replay']:
        D=json.loads(cert.read_text())
        r=test(D['line'],D['serial'])
        assert json.loads(json.dumps(r))==D
        print('identical',cert.name)
    else:
        import subprocess
        if args==['--from-dual-search']:
            D=json.loads(cert.read_text())
            assert D['serial']==0
            data=subprocess.check_output([sys.executable,str(SCR/'gen.py'),str(BANK)])
            search=subprocess.check_output([str(SCR/'search'),str(D['sd']),'1','1','87','84','5'],input=data).decode().splitlines()
            assert D['line'] in search
            r=test(D['line'],D['serial'])
            assert json.loads(json.dumps(r))==D
            print('identical',cert.name)
        else:
            if len(args)!=1:raise ValueError('use --replay, --from-dual-search or a file of output lines')
            for n,line in enumerate(Path(args[0]).read_text().splitlines()):
                if n<SEED_START-1:continue
                r=test(line,n)
                if r:
                    dest=SCR/f'candidate{BANK}.json'
                    dest.write_text(json.dumps(r))
                    print('wrote',dest)
                    break
            else:raise ValueError('no joint interpolation candidate')
