"""Check the CCX data path even for arbitrary XOR injections at all CCXs."""
from pathlib import Path
import sys
from collections import Counter
import kickmix as km
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from drop import read

def describe(folder,k):
    c=km.Circuit.from_file(str(Path(folder)/f'angle_k_{k}.kmb'))
    ops=Counter(x.split()[0] for x in str(c).splitlines() if not x.startswith(('APPEND_TO_REGISTER ', 'REGISTER ')))
    if ops.total()!=len(c): raise ValueError('unexpected KMB metadata')
    return c.num_bits,ops

def check(src,dst):
    total=[Counter(),Counter()]
    peak=[0,0]
    for k in range(15):
        v,steps,xy,u,out=read(src,k)
        w,other,controls,values,final=read(dst,k)
        if v!=w or xy!=controls or u!=values or out!=final:
            raise ValueError(f'bank {k}: different input, CCX controls, or output path')
        sizes=[]
        for i,d in enumerate((src,dst)):
            width,ops=describe(d,k)
            peak[i]=max(peak[i],width)
            total[i]+=ops
            sizes.append(width)
        print('bank',k,'CCX',len(xy),'classical',*sizes,'PASS')
    print('peak classical',*peak)
    for name in sorted(set(total[0])|set(total[1])):
        print(name,total[0][name],total[1][name])
    print('instructions',total[0].total(),total[1].total())

if __name__=='__main__':
    check(*sys.argv[1:])
