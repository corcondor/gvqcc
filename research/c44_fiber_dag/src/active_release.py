"""Active assignment-cycle constraints in a variational SQP for the one-body boundary."""
from cell_descent import Chart,Model,Cell,pack,norm,two_loop,I,J,S
import numpy as np, scipy.linalg as la
from scipy.optimize import linear_sum_assignment
import sys,json,argparse
from pathlib import Path
ar=np.arange(76)
class Assignment(Cell):
    def competitors(self,y,d):
        h,e,V,U=self.spectrum(y,d);o=abs(U);p=self.p
        found=set()
        # Cheapest assignment avoiding each selected edge. Decompose differences
        # into cycles: every such cycle defines its own valid inequality.
        pinv=np.argsort(p)
        for j in ar:
            A=o.copy();A[j,p[j]]=-100.;q=linear_sum_assignment(-A)[1]
            perm=pinv[q];seen=set()
            for k in np.flatnonzero(q!=p):
                if k in seen:continue
                cyc=[];cur=k
                while cur not in seen:
                    cyc.append(cur);seen.add(cur);cur=perm[cur]
                a=p.copy();a[cyc]=q[cyc];found.add(tuple(a.tolist()))
        matches=o[:,p]
        diag=np.diag(matches)
        pair_margin=diag[:,None]+diag[None,:]-matches-matches.T
        for i,j in zip(*np.where(np.triu(np.ones_like(matches),1).astype(bool)&(pair_margin<1e-3))):
            q=p.copy();q[[i,j]]=q[[j,i]];found.add(tuple(q.tolist()))
        return sorted(((float((o[ar,p]-o[ar,q]).sum()),q) for q in found),key=lambda m:m[0])
    def evaluate(self,chart,v,active):
        y,d=chart.decode(v);h,e,V,U=self.spectrum(y,d);M=self.M;p=self.p
        r=h-M.P1@e[p];g=2*(r-pack(V[:,p].T)@(M.P1.T@r));gh=[g];vals=[r@r]
        den=e[None,:]-e[:,None];np.fill_diagonal(den,np.inf)
        for q in active:
            q=np.asarray(q);rows=ar[p!=q];vals.append(sum(abs(U[rows,p[rows]])-abs(U[rows,q[rows]])))
            w=np.zeros_like(V)
            for i in rows:
                w[:,p[i]]+=np.sign(U[i,p[i]])*M.u[i]
                w[:,q[i]]-=np.sign(U[i,q[i]])*M.u[i]
            T=(V.T@w)/den;g=V@((T+T.T)*.5)@V.T;gh.append(g[I,J]*S)
        jac=[]
        for g in gh:
            z=(M.flat.T@g).reshape(M.r,M.b)
            jac.append(chart.grad(-z[:,:,None]*d[:,None,:],-(y.transpose(0,2,1)@z[...,None])[...,0]))
        return np.array(vals),np.array(jac),linear_sum_assignment(-abs(U))[1],M.const+np.sum(abs(e)-e)+.5*np.sum(d*d)

def run(M,start,cap,out,iters,margin=3e-7):
    from variational import load_seed
    y,d=load_seed(M,start);chart=Chart(M,y,d);cell=Assignment(M,(y,d));x=np.zeros(y.size+d.size)
    active=[q for m,q in cell.competitors(y,d) if m<3e-5];mem=[];history=[];events=[]
    out.mkdir(parents=True,exist_ok=True)
    def retract(v):
        targets=np.r_[(cap/1000)**2,[margin]*len(active)]
        for _ in range(12):
            val,j,perm,gap=cell.evaluate(chart,v,active)
            if abs(val[0]-targets[0])<1e-15 and np.all(abs(val[1:]-margin)<1e-10):
                return v,j,perm,gap,val
            scale=np.linalg.norm(j,axis=1);A=j/scale[:,None];err=(val-targets)/scale
            dv=A.T@la.lstsq(A@A.T,err,cond=1e-12)[0]
            if norm(dv)>.25:break
            v=v-dv
        return None
    def proj(v,j):
        scale=np.linalg.norm(j,axis=1);A=j/scale[:,None];l=la.lstsq(A@A.T,A@v,cond=1e-12)[0]
        return v-l@A,l/scale
    def fg(x,j):
        y,d=chart.decode(x);f,g=M.two(y);g,l=proj(chart.grad(g,0*d),j);return f,g,l
    ret=retract(x)
    if ret is None:raise RuntimeError('initial retraction')
    for _ in range(8):
        x,j,perm,gap,val=ret
        if np.array_equal(perm,cell.p):break
        q=tuple(perm.tolist())
        if q in active:raise RuntimeError('margin did not restore designated assignment')
        active.append(q);ret=retract(x)
        if ret is None:raise RuntimeError('initial active-set retraction')
    if not np.array_equal(perm,cell.p):raise RuntimeError('no valid initial assignment')
    f,g,l=fg(x,j)
    for it in range(iters+1):
        # Release an inequality when descending into the feasible side improves the objective.
        if active and it % 25 == 0 and min(l[1:]) < -2e-10:
            ix=int(np.argmin(l[1:]))
            dropped=active.pop(ix)
            rr=retract(x)
            if rr is None or not np.array_equal(rr[2],cell.p):
                active.insert(ix,dropped)
            else:
                x,j,_,gap,val=rr
                f,g,l=fg(x,j)
                mem.clear()
                events.append(dict(it=it,released=np.flatnonzero(cell.p!=dropped).tolist()))
        if it%20==0 or it==iters:
            best=dict(iteration=it,e1_mha=np.sqrt(val[0])*1000,e2_mha=np.sqrt(f)*1000,gap=gap,gradient=norm(g),active_cycles=[np.flatnonzero(cell.p!=q).tolist() for q in active],margins=val[1:].tolist(),level_multiplier=-l[0],cycle_multipliers=l[1:].tolist())
            history.append(best);print(best,flush=True);M.save(out/'submission.npz',*chart.decode(x));(out/'history.json').write_text(json.dumps(history,indent=2))
        if it==iters or norm(g)<2e-11:break
        direction=-proj(two_loop(g,mem),j)[0]
        if not mem:direction*=150
        if g@direction>=0:mem.clear();direction=-g*150
        if norm(direction)>.025:direction*=.025/norm(direction)
        accepted=False;competitor=None
        for k in range(22):
            step=2.**-k;result=retract(x+step*direction)
            if result is None:continue
            xn,jn,pn,gn,valn=result
            if not np.array_equal(cell.p,pn):
                competitor=tuple(pn.tolist());continue
            if gn<=3.914899:continue
            fn,gg,ln=fg(xn,jn)
            if fn<f and fn<=f+.0001*step*(g@direction):
                dx=xn-x;dg=gg-g;curv=dx@dg
                if curv>1e-21:mem.append((dx,dg,1/curv));mem=mem[-22:]
                x,j,gap,val,f,g,l=xn,jn,gn,valn,fn,gg,ln;accepted=True;break
        if competitor is not None and (not accepted or k>=6):
            yy,dd=chart.decode(x);near=[q for m,q in cell.competitors(yy,dd) if m<2e-5 and q not in active]
            if near:
                active.extend(near);mem.clear();rr=retract(x)
                if rr is None:break
                x,j,pn,gap,val=rr
                if not np.array_equal(pn,cell.p):raise RuntimeError('assignment changed')
                f,g,l=fg(x,j);events.append(dict(it=it,active=len(active)));continue
        if not accepted:
            if mem:mem.clear();continue
            break
    M.save(out/'submission.npz',*chart.decode(x))
    (out/'final.json').write_text(json.dumps(dict(iterations=it,e1_mha=np.sqrt(val[0])*1000,e2_mha=np.sqrt(f)*1000,gap=gap,gradient=norm(g),events=events,level_multiplier=-l[0],slope=l[0]*np.sqrt(val[0]/f),active_cycles=[np.flatnonzero(cell.p!=q).tolist() for q in active],margins=val[1:].tolist(),cycle_multipliers=l[1:].tolist()),indent=2))
if __name__=='__main__':
    a=sys.argv;run(Model(a[1],a[2]),a[3],float(a[4]),Path(a[5]),int(a[6]))
