"""Confluent first column, lazy row order and polynomial derivative before root scan."""
from decoder import *
from phase import EX,LG,scalar,inverse
import functools
@functools.lru_cache(None)
def map_const(c):
    return list(scalar(c))
def dft_matrix(sign):
    return [[EX[(sign*i*j*117)%4095] for j in range(35)] for i in range(35)]
def padmul(b,x,c):
    y=[0]*35
    for i,v in enumerate(x):
        for j,a in enumerate(c):y[(i+j)%35]^=m(v,a)
    return y
class Lazy(Build):
    def line(self,x,y,v):
        for i,j in map_const(v):self.two(x[i],y[j])
    def transform(self,words,reverse):
        for w in words:
            for i,j in (reversed(basis()) if reverse else basis()):self.two(w[i],w[j])
    def wronskian(self,d,a):
        # W(Y) = P_even(Y) C_odd(Y) + P_odd(Y) C_even(Y).
        # P is monic of degree 35 and C has degree <=34.
        # A 35-point multiplicative DFT fits exactly, including roots of P.
        ws=self.words(35)
        q,t=self.tmp[:12],self.tmp[12:24]
        for out,row in zip(ws,dft_matrix(1)):
            for j in (0,1):
                z=d[j::2];v=a[1-j::2]
                def eval_point():
                    for u,k in zip(z,row):self.line(u,q,k)
                    for u,k in zip(v,row):self.line(u,t,k)
                eval_point()
                self.mul(q,t,out,'odd_product')
                eval_point()
        # Transform the 35 values into 35 coefficients in place. Gaussian elimination
        # is done while constructing the circuit on a constant matrix, never on the shot.
        rows=dft_matrix(-1)
        instructions=[]
        for i in range(35):
            assert rows[i][i]
            k=inverse(rows[i][i])
            if k!=1:
                rows[i]=[m(k,u) for u in rows[i]]
                # undo row scaling in the reversed list
                mat=[dual(1<<j,[fi[m(inverse(k),v)] for v in F]) for j in range(12)]
                instructions.append([(ws[i][u],ws[i][v]) for u,v in linear_map(mat)])
            for j in range(35):
                if j==i or not rows[j][i]:continue
                k=rows[j][i]
                rows[j]=[v^m(k,u) for u,v in zip(rows[i],rows[j])]
                instructions.append([(ws[i][u],ws[j][v]) for u,v in map_const(k)])
        assert rows==np.eye(35,dtype=int).tolist()
        for instr in reversed(instructions):
            for u,v in instr:self.two(u,v)
        self.charge('odd_product')
        return ws
    def build(self,wr=True):
        s=[list(range(12*i,12*i+12)) for i in range(70)]
        r=s[::-1];z=self.words(70)
        d=self.words(36);a=self.words(36)
        l=self.alloc(6);pivots=self.alloc(70)
        self.transform(s,False)
        self.X(z[0][0]);self.X(d[0][0])
        for k,p in enumerate(pivots):
            n=min(36,k+1);nn=min(36,k+2)
            if k:self.swaprows(pivots[k-1],r[:1],z[:1])
            self.charge('row_exchanges')
            self.choose(r[0],z[0],l,k,p);self.charge('pivot_and_degree')
            self.swaprows(p,r[:1],z[:1])
            if k:self.two(pivots[k-1],p)
            self.swaprows(p,r[1:],z[1:]);self.swaprows(p,d[:n],a[:n])
            if k:self.two(pivots[k-1],p)
            self.charge('row_exchanges')
            c=r[0];self.div(c,z[0]);self.charge('division')
            for i in range(1,len(r)):self.mul(c,z[i],r[i],'residual')
            self.charge('residual')
            for i in range(n):self.mul(c,a[i],d[i],'first_column')
            self.charge('first_column')
            self.move(a[:nn],1)
            r=r[1:];z=z[:-1]
        # p69=0 on every valid input as D(0)!=0. Also restore the orientation off promise.
        self.swaprows(pivots[-1],d,a);self.charge('row_exchanges')
        d=d[1:]+d[:1]
        for i,q in enumerate(l):
            self.move(d,-(1<<i),q);self.move(a,1<<i,q)
        self.charge('align')
        if wr:a=self.wronskian(d,a[:35])
        self.transform(d[:35]+a[:35],True)
        for w,r in zip(d[:35]+a[:35],s):
            for i,j in zip(w,r):self.two(i,j,34)
def generate(wr=True):
    base='wr_' if wr else 'lazy_'
    w=Lazy();w.build(wr)
    print(w.end,w.detailed,w.numproducts,flush=True)
    stage=HERE.parent/'phase'/('wr.kmb' if wr else 'tower_phase.kmb')
    info=dict(prefix_paid_by_step=w.detailed,field_products=w.numproducts,phase=sha(stage))
    for name in ('prefix','full'):
        path=HERE/(base+name+'.kmb')
        merge(w,w.end,stage,path,name=='full')
        info[name]=summary(path);print(info[name],flush=True)
        (HERE/(base+'decoder.json')).write_text(json.dumps(info,indent=2)+'\n')
if __name__=='__main__':generate(sys.argv[1]=='wr')
