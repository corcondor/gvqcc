"""Native paired regression for a physical reset/measurement-record patch."""
from pathlib import Path
import json, mmap, sys, tempfile
import numpy as np
from coin_probe import inputs
from full_check import header, chunks, km, archived_cases

def simulate(path,cases):
    with path.open('rb') as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mm,tempfile.TemporaryDirectory() as td:
        q,b,names,regs,ps=header(mm)
        sr=km.array([km.q(x-(1<<31)) for i in range(70) for x in names['S'+str(i)]])
        er=km.array([km.b(x) for i in range(4095) for x in names['E'+str(i)]])
        qr=km.array([km.q(i) for i in range(q)])
        sims=[]
        for i,part in enumerate(chunks(mm,q,b,names,regs,ps,Path(td)/'part.kmb')):
            c=km.Circuit.from_file(str(part))
            if not i:
                for _,seed,a,e,ph in cases:
                    u=km.Simulator(batch_size=len(ph),seed=seed,debug_print=False,counting_operations=True)
                    u.use_same_registers_as(c);u.write_across_shots(sr,a);u.write_across_shots(er,e);sims.append(u)
            for u in sims:u.do(c)
            del c
        return [{ 'q': u.read_across_shots(qr),'s':u.read_across_shots(sr),'e':u.read_across_shots(er),'ph':u.read_phase_flipped_across_shots(), 'paid':int(u.operation_statistics().num_toffoli_like)} for u in sims]

def main(args):
    paths=list(map(Path,args[:2])); n=128; seed=202611290853
    g,a,e,w=inputs(n); cases=[('targeted',seed,a,e,w)]
    if len(args)>2:cases+=list(archived_cases(Path(args[2])))
    parent,patch=(simulate(p,cases) for p in paths)
    out={}
    for (name,s,si,ei,ph),p,t in zip(cases,parent,patch,strict=True):
        old=p['ph']!=ph; new=t['ph']!=ph
        metrics={'value_old':(p['s']!=si).any(axis=0),'value_new':(t['s']!=si).any(axis=0),
        'phase_old':old,'phase_new':new,'phase_fixed':old&~new,'phase_regressions':new&~old,
        'any_qubit_changed':(p['q']!=t['q']).any(axis=0),'public_mask_changed':(p['e']!=t['e']).any(axis=0)}
        div=len(g) if name=='targeted' else 1
        out[name]={'shots':len(ph),'groups':g if div>1 else [name],'paid':[p['paid'],t['paid']],
            **{k:list(map(int,x.reshape(div,-1).sum(axis=1))) for k,x in metrics.items()}}
    print(json.dumps(out,indent=2))
if __name__=='__main__':main(sys.argv[1:])
