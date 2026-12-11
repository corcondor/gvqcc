"""Over-approximate classical-coin dependence of the quantum data wires."""
import argparse,json
from pathlib import Path
from trace_kmb import km
def main(a):
    c=km.Circuit.from_file(str(a.parent));L=str(c).splitlines()
    q=[0]*c.num_qubits;b=[0]*c.num_bits; stack=[0];targets={}
    for i,l in enumerate(L):
        op,*s=l.split()
        iflags=[int(v[1:]) for v in s[s.index('if')+1:]] if 'if' in s else []
        w=[int(x[1:]) for x in (s[:s.index('if')] if 'if' in s else s) if x.startswith('q')]
        m=stack[-1]
        for j in iflags:m|=b[j]
        if op=='PUSH_CONDITION':stack.append(m);continue
        if op=='POP_CONDITION':stack.pop();continue
        if i in a.sites or op=='CCX':
            bits=m
            for j in w[:2]:bits|=q[j]
            def db(x): return [k for k in range(x.bit_length()) if x>>k&1]
            if i in a.sites or bits.bit_count()<=4 and bits:
                targets[i]=dict(line=l,dependencies=db(bits),individual=[db(q[j]) for j in w],envelope=db(m))
        if op=='BIT_INVERT':b[int(s[0][1:])]|=m
        elif op=='HMR':
            j=int(s[1][1:]);b[j]=(1<<j)|(m|b[j] if m else 0)
            q[w[0]]=q[w[0]]|m if m else 0
        elif op=='CX':q[w[1]]|=q[w[0]]|m
        elif op=='CCX':q[w[2]]|=q[w[0]]|q[w[1]]|m
        elif op=='X':q[w[0]]|=m
        elif op=='SWAP':
            if m:q[w[0]]=q[w[1]]=q[w[0]]|q[w[1]]|m
            else:q[w[0]],q[w[1]]=q[w[1]],q[w[0]]
        elif op=='CSWAP':q[w[1]]=q[w[2]]=q[w[0]]|q[w[1]]|q[w[2]]|m
        else:assert op in ('Z','CZ','CCZ','Z_POW','NEG','APPEND_TO_REGISTER','REGISTER'),op
    a.out.write_text(json.dumps(targets,indent=2))
    print(len(targets),{i:targets.get(i) for i in a.sites},flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True);p.add_argument('--sites',nargs='+',default=[11499],type=int);main(p.parse_args())
