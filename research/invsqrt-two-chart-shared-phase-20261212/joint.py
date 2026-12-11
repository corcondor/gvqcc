"""Two coherently selected InvSqrt intervals with a shared phase datapath."""
import math,json,hashlib
from pathlib import Path
from fractions import Fraction as F
import kickmix as km
from fit_shared import model, ref, W
from product_phase import params
def ar(q):return km.array(q)
def unand(c,a,b,t,z):
    c.hmr(t,z);c.push_condition(z);c.cz(a,b);c.pop_condition()
def fan(c,p,ts):
    for t in ts:c.cx(p,t)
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

def add(c,x,d,r,k,s,ctrl=True):
    y=x[k:16-r]
    if not y:return
    pad=[q for q in x[:16] if q not in y][:len(d)-len(y)]
    assert len(pad)+len(y)==len(d)
    if s>0:
        c.iadd(ar(y+pad),target=ar(d),control=ctrl)
        c.isub(ar(pad),target=ar(d[len(y):]),control=ctrl)
    else:
        c.iadd(ar(pad),target=ar(d[len(y):]),control=ctrl)
        c.isub(ar(y+pad),target=ar(d),control=ctrl)
def arithmetic(c,x,d,r,sl0,sl1,sdir):
    sl0=list(map(tuple,sl0));sl1=list(map(tuple,sl1))
    shared=[v for v in sl0 if v in sl1]
    tasks=[(s,k,True) for s,k in shared]+[(s,k,1) for s,k in sl1 if (s,k) not in shared]+[(s,k,0) for s,k in sl0 if (s,k) not in shared]
    if sdir<0:tasks.reverse()
    for s,k,kind in tasks:
        if kind is True:add(c,x,d,r,k,s*sdir)
        else:
            sel=x[16]
            if kind==0:c.x(sel)
            add(c,x,d,r,k,s*sdir,sel)
            if kind==0:c.x(sel)

def phase(c,x,d,cut,coin,group):
    a,b=[params(1,j)[1] for j in (1,2)]
    off=F(b[0])*F(2)**-10
    lin=[F() for _ in range(16+W+1)]
    sel=x[16]
    c.x(x[15])
    terms={}
    for i in range(16):
        sign=-1 if i==15 else 1
        lin[i]+=F(b[1])*F(2)**(1+i-31)*sign
        v=F(a[1]-b[1])*F(2)**(i-31)*sign
        lin[i]+=v;lin[-1]+=v
        c.cx(x[i],sel);c.z_pow(sel,-v);c.cx(x[i],sel)
        for j in range(W):
            v=F(2)**(i+j-51)*(-1 if (i==15)^(j==W-1) else 1)
            if i+j<cut:lin[i]+=v;lin[16+j]+=v;off-=v/4
            else:terms.setdefault(v,[]).append((i,j))
    work=x[18:]
    for v,ts in terms.items():
        n=(len(ts)//3)*3 if group else 0
        for h in range(0,n,3):
            t=ts[h:h+3]
            for k,(i,j) in enumerate(t):c.ccx(x[i],d[j],work[k])
            p0,q,u,w=work
            c.cx(p0,q);c.cx(p0,u);c.cx(p0,w);c.ccx(q,u,w);c.cx(q,u);c.cx(p0,u)
            c.z_pow(u,2*v);c.z_pow(w,4*v)
            c.cx(p0,u);c.cx(q,u);c.ccx(q,u,w);c.cx(p0,w);c.cx(p0,u);c.cx(p0,q)
            for k,(i,j) in enumerate(t):unand(c,x[i],d[j],work[k],coin)
        for i,j in ts[n:]:
            lin[i]+=v;lin[16+j]+=v
            c.cx(x[i],d[j]);c.z_pow(d[j],-v);c.cx(x[i],d[j])
    lin[-1]+=F(a[0]-b[0])*F(2)**-9
    for q,v in zip(x[:16]+d+[sel],lin):
        if v:c.z_pow(q,v)
    c.x(x[15])
    return off

def build(opt,compress,group=False):
    c=km.CircuitBuilder();c.set_max_qubits(34)
    x=list(c.alloc_qubits(22));ext=list(c.alloc_qubits(12));coin=c.alloc_bits(1)[0]
    # On the union, x17 is always the complement of x16.
    c.cx(x[16],x[17]);c.x(x[17]);c.x(x[21])
    d=[x[17]]+ext;w=x[18:]
    r=opt['r'];addr=[x[16]]+list(reversed(x[16-r:16]))
    t=[x&8191 for x in opt['tables'][1]+opt['tables'][0]]
    ss=opt.get('slopes_by_chart',[opt.get('slopes')]*2)
    lut(c,addr,d,w,t,coin,compress)
    c.free(ar(w));arithmetic(c,x,d,r,ss[1],ss[0],1);assert set(c.alloc_qubits(4))==set(w)
    off=phase(c,x,d,opt['cut'],coin,group)
    c.free(ar(w));arithmetic(c,x,d,r,ss[1],ss[0],-1);assert set(c.alloc_qubits(4))==set(w)
    lut(c,addr,d,w,t,coin,compress)
    c.x(x[21]);c.x(x[17]);c.cx(x[16],x[17])
    return c.finish_circuit(),off

def test(c,opt,off):
    ss=opt.get('slopes_by_chart',[opt.get('slopes')]*2)
    records={};paid=fine=None
    for j,sl,t in zip(opt['charts'],ss,opt['tables']):
        ys=model(j,opt['r'],sl,opt['cut'],t)['approx']
        v,tol=ref(j);l=2097152+j*65536
        err=0.;margin=1.;ratio=0.
        q=[km.q(i) for i in range(c.num_qubits)]
        for seed in range(2):
            for lo in range(0,65536,1024):
                xs=range(l+lo,l+lo+1024)
                inp=[sum(((x>>k)&1)<<i for i,x in enumerate(xs)) for k in range(c.num_qubits)]
                sim=km.Simulator(batch_size=1024,counting_operations=True,seed=0x19337+seed*121+lo)
                sim.use_same_registers_as(c);sim.write_across_shots(q,inp);sim.do(c)
                assert list(sim.read_across_shots(q,out=int))==inp
                st=sim.operation_statistics()
                pp=st.num_toffoli_like/1024;rp=st.num_z_pow(min_clifford_hierarchy_level=4)/1024
                if paid is None:paid,fine=pp,rp
                assert paid==pp and fine==rp
                for h in range(1024):
                    y=float((sim.read_shot_phase(h)/2+off)%1)
                    r=abs(y-v[lo+h])
                    err=max(err,abs(y-ys[lo+h]));ratio=max(ratio,r/tol[lo+h])
                    margin=min(margin,tol[lo+h]-r)
        assert err<4e-16 and ratio<1,(j,ratio,err)
        records[j]=dict(start=l,stop=l+65535,unique=65536,seeds=2,max_ratio=ratio,min_margin=margin,model_delta=err)
    eps=math.pi*min(x['min_margin'] for x in records.values())/fine
    C=paid+fine*(.56*math.log2(1/eps)+5.3)/4
    return dict(phase_and_restoration_errors=0,executed_paid=paid,fine_rotations=fine,conditional_C=C,
                width_times_C=c.num_qubits*C,charts=records)

def main():
    root=Path('artifacts');root.mkdir(exist_ok=True)
    rec=[]
    for name in ('fit','cond'):
        opt=json.loads(Path(name+'.json').read_text())
        for cmp,t in ((False,False),(True,False),(True,True)):
            c,off=build(opt,cmp,t);assert c.num_qubits==34
            path=root/(name+('_triple' if t else ('_xor_leaf' if cmp else '_explicit_leaf'))+'.kmb')
            c.to_file(path,'kmb');c=km.Circuit.from_file(path,format='kmb')
            r=test(c,opt,off)
            r.update(dict(binary=path.name,bytes=path.stat().st_size,len=len(c),qubits=34,options=name+'.json',
                cutoff=opt['cut'],common_phase_offset=str(off),sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
            rec.append(r);print(r,flush=True)
    (root/'receipt.json').write_text(json.dumps(rec,indent=2)+'\n')
if __name__=='__main__':main()
