from spaces import *
idx=int(os.getenv('CASE','0'))
hits=json.loads((cache/'hits.json').read_text())
first,GG=hits[idx]
sub=cache/('v'+str(idx))
sub.mkdir(exist_ok=True)
FF=[z for i in first for z in F[2*i:2*i+2]]
assert len(FF)==66
def pilot():
 rng.seed(SEED_START*21275+idx*313)
 for trial in range(190):
    U=fix14_136.copy();G=[]
    def insert(a,b):
        p=apply(U,a)&apply(U,b)
        assert rank(U+E1_136+[p])==len(U)+31 and ext136(p&M132)==p
        U.append(p);G.append((a,b,p))
    for x,y,z in GG:insert(x,y);assert U[-1]==z
    log('building',trial,len(U),rank(U+FF))
    while len(U)<20:
        insert(*call_target_step(U,P_H136,orth(U+E1_136,136)[:60],136,100000,rng.getrandbits(48)))
    while rank(U+FF)<87:
        P=orth(U+FF,136)
        assert len(P)<=64
        res=call_target_step(U,P+[0]*(64-len(P))+P_H136,orth(U+E1_136,136)[:60],136,30000000,rng.getrandbits(48),True)
        if res is None:break
        a,b,c,d=res
        insert(a,b); insert(c,d)
        log('pair',len(U),rank(U+FF))
    if rank(U+FF)!=87:continue
    P=orth(U+FF,136)
    while len(U)<63:
        d=len(U)
        res=call_target_step(U,P,orth(U+E1_136,136)[:60],136,max(250000,1<<max(0,min(24,52-d))),rng.getrandbits(48))
        if not res:log("miss",d);break
        insert(*res)
        if d<31 or d%10==9:log("growth",len(U))
    if len(U)==63:return U,G,P
 raise ValueError('growth')
ck=sub/'pair.json'
if not ck.exists():ck.write_text(json.dumps(pilot()))
U,G,P=json.loads(ck.read_text())
cache=sub
first_gates=first
rem_gates=[i for i in range(94) if i not in first]
cols_rem=fix17_g+[u for i in rem_gates for u in (um_g[i],vm_g[i])]
M_EV=sum(1<<(2*i)for i in range(len(rem_gates)))
