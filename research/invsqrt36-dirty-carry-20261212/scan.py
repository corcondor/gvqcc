"""Find future CCX products in the affine information of retiring wires."""
import random, hashlib, json
from pathlib import Path
from kmb import read

FILE=Path('combined36.kmb')
PIN='8c437657f3ddb48704bf250b04b6117c04e3d7820bfb387de9c9177b83dfa5df'
MOD=3133452
h,g,rows=read(FILE.read_bytes())
assert hashlib.sha256(FILE.read_bytes()).hexdigest()==PIN
vals=[(o&127,w,k,j) for o,w,k,j,_ in rows]
depth=[]; d=0
for o,w,k,c in vals:
    if o==1 and c is None:d-=1
    depth.append(d)
    if o==1 and c is not None:d+=1
assert not d
def candidates():
    for i,(o,w,b,j) in enumerate(vals):
        if o!=80 or j is not None or depth[i]!=0:continue
        q,=w
        sites=[]
        for x in range(i+1,len(vals)):
            v,a,k,c=vals[x]
            if q in a:break
            if v==49 and depth[x] in (0,1):sites.append(x)
        if sites:yield i,sites
def track(xs,mode,candidates=None,stopped=None):
    N=len(xs)
    ONE=(1<<N)-1
    regs=[int.from_bytes(bytes(sum(((xs[x]>>k)&1)<<(x-i) for x in range(i,min(i+8,N))) for i in range(0,N,8)),'little') for k in range(22)]+[0]*14
    r=random.Random(90421+mode)
    guard={};stack=[1]
    i_to_sites={} if candidates is None else candidates
    j_to_i={}
    for i,sites in i_to_sites.items():
        for j in sites:j_to_i.setdefault(j,[]).append(i)
    old={}; ans=[]; hits=set()
    for i,(o,w,k,j) in enumerate(vals):
        if stopped is not None and i>stopped:break
        c=1 if j is None else guard.get(j,0)
        if o==1:
            if j is None:stack.pop()
            else:stack.append(stack[-1]&c)
            continue
        on=stack[-1]&c
        if i in i_to_sites:old[i]=regs[w[0]]
        if not on:continue
        if i in j_to_i:
            a,b,t=w
            prod=regs[a]&regs[b]
            for p in j_to_i[i]:
                u=old[p]; q=vals[p][1][0]; delta=u^prod
                if not u or u==ONE:continue
                hits.add((p,i))
                for off in (0,ONE):
                    if delta==off and q!=t:ans.append((p,i,-1,int(bool(off))))
                    for v in range(36):
                        if v not in (q,t) and regs[v] and delta==(regs[v]^off):
                            ans.append((p,i,v,int(bool(off))))
        if o==80:
            regs[w[0]]=0
            guard[k]= mode&1 if mode<=1 else r.getrandbits(1)
        elif o==66:guard[k]=1-guard.get(k,0)
        elif o in (17,33,49):
            prod=ONE
            for a in w[:-1]:prod&=regs[a]
            regs[w[-1]]^=prod
        elif o in (34,50):
            a,b=w[-2:];p=(regs[a]^regs[b])&(ONE if o==34 else regs[w[0]])
            regs[a]^=p;regs[b]^=p
        else:assert o in (0,16,19,32,48),o
    return set(ans),hits
if __name__=='__main__':
    rr=random.Random(190744)
    xs=list(range(1,4097))+rr.sample(range(4097,MOD+1),4096)
    pool=dict(candidates())
    stage=[]
    found=None
    for mode in range(18):
        ans,hits=track(xs,mode,pool)
        if found is None:found=ans
        else:found={z for z in found if z[:2] not in hits or z in ans}|{z for z in ans if z[:2] not in seen}
        seen=(set() if mode==0 else seen)|hits
        stage.append([mode,len(ans),len(found)])
    print(json.dumps(dict(wires=len(pool),pairs=sum(map(len,pool.values())),stages=stage,survivors=sorted(found)),indent=2))
