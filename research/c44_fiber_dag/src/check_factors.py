"""Evaluate reachable row trajectories for paired affine-factor replacements."""
import argparse, json, sys
from pathlib import Path
import numpy as np

def main():
    ap=argparse.ArgumentParser()
    for name in ('family','base','screen','output'):
        ap.add_argument('--'+name,type=Path,required=True)
    args=ap.parse_args();sys.path[:0]=[str(args.base),str(args.base/'baseline')];from native_kmb import NativeKMB,Op
    from verify_native_extended import parse,run,packed
    nc=[NativeKMB.read(args.family/f'angle_k_{k}.kmb') for k in range(15)]
    cs=[parse(args.family/f'angle_k_{k}.kmb') for k in range(15)]
    W=np.load(args.family/'submission.npz')['angle_words']; inp=json.loads(args.screen.read_text());out=args.output;out.mkdir(exist_ok=True)
    def pre(record):
        a,b,t=record['wires']; seq=[]
        for target,tag in [(a,record['da']),(b,record['db'])]:
            for j in range(129):
                if tag>>j&1:
                    assert j==128 or j not in [a,b,t]
                    seq.append(Op(17,(target,)) if j==128 else Op(33,(j,target)))
        return seq
    seen=set();rows_out=[]
    for ix,record in enumerate(inp['records']):
        k=record['bank'];ids=np.array(record['rows']);n=len(ids);mask=(1<<n)-1
        co=cs[k].copy();i=record['index'];seq=pre(record)
        pp=[(o.raw,o.wires,None,None) for o in seq]
        aff=[(17,(record['wires'][2],),None,None) if j==128 else (33,(j,record['wires'][2]),None,None) for j in range(129) if record.get('aff',0)>>j&1]
        co['ops']=co['ops'][:i]+pp+co['ops'][i:i+1]+list(reversed(pp))+aff+co['ops'][i+1:]
        regs=co['registers']; sel=regs['selection'];wires=sum((regs[f'word_{j}']for j in range(5)),())
        st=[0]*co['header'][1]
        for b,w in enumerate(sel):st[w]=packed((ids>>b)&1)
        if k:
            for j,w in enumerate(wires):st[w]=packed((W[ids,5*k-5+j//7]>>(j%7))&1)
        begin=st.copy();tables=W[ids].copy();ok=True
        for l in range(k,15):
            c=co if l==k else cs[l]
            dd,ph=run(c,st,mask)
            if ph or any(dd) or any(st[w] for w in range(46,len(st))) or any(st[w]!=begin[w] for w in sel):ok=False;break
            for j,w in enumerate(wires):
                col=5*l+j//7; b=j%7
                if not b:tables[:,col]=0
                tables[:,col]|=np.array([(st[w]>>h)&1 for h in range(n)])<<b
        if not ok:continue
        for l in reversed(range(k,15)):
            dd,ph=run(co if l==k else cs[l],st,mask)
            if ph or any(dd) or any(st[w] for w in range(46,len(st))) or any(st[w]!=begin[w] for w in sel):ok=False;break
            for j,w in enumerate(wires):
                goal=packed((tables[:,5*l-5+j//7]>>(j%7))&1) if l else 0
                if st[w]!=goal:ok=False;break
            if not ok:break
        if not ok or not np.any(tables!=W[ids]):continue
        key=(tuple(ids),tables.tobytes())
        if key in seen:continue
        seen.add(key)
        rec=record|dict(id=ix,words=tables.tolist(),changed_words=int(np.count_nonzero(tables!=W[ids])))
        rows_out.append(rec)
    (out/'feasible.json').write_text(json.dumps(rows_out,indent=2)+'\n')
    print(len(inp['records']),len(rows_out),[(r['id'],r['bank'],r['rows'],r['changed_words']) for r in rows_out][:25])
if __name__=='__main__':main()
