"""Replace two converter stages of exact #502 tapes, retaining the phase-mask gauge.
Requires exact #500 generated stages and the #502 research ZIP.
"""
import json,collections,zipfile,sys
from pathlib import Path
sys.path.insert(0,'base');import splice
def replace(base,old,new):
    h,pk,b=splice.parse(base);ho,_,o=splice.parse(old);hn,_,n=splice.parse(new)
    assert h[1]==ho[1]==hn[1]==894 and h[2]>=ho[2]==hn[2]
    hay,needle=bytes(b[1]),bytes(o[1]);at=hay.find(needle);assert at>=0 and hay.find(needle,at+1)<0
    start=splice.offsets(b[1][:at]);end=splice.offsets(o[1]);C={}
    for k in range(1,10):
        oo=splice.mapped(k,o[k]);nn=splice.mapped(k,n[k]);assert b[k][start[k]:start[k]+end[k]]==oo,(k,at)
        C[k]=b''.join([b[k][:start[k]],nn,b[k][start[k]+end[k]:]])
    hh=list(h);hh[4:10]=[len(C[1])]+[len(C[k])//4 for k in (2,5,7,8,9)]
    return b''.join([base[:16],splice.H.pack(*hh)]+[y for k,v in pk for y in (splice.P.pack(k,len(C.get(k,v))),C.get(k,v))]),at

def main(z):
    manifest=json.loads(z.read('combined500_manifest.json'));result=[]
    for r in manifest:
        raw=z.read(r['file']);assert splice.digest(raw)==r['sha256'];oldraw=raw;pos=[]
        for b in (0,1):
            raw,at=replace(raw,Path(f'retained_None_{b}.kmb').read_bytes(),Path(f'liveconv_None_{b}.kmb').read_bytes());pos.append(at)
        h,pk,b=splice.parse(raw);ho,pko,bo=splice.parse(oldraw);assert [bytes(v)for k,v in pk if k==0]==[bytes(v)for k,v in pko if k==0]
        c=collections.Counter(b[1]);c0=collections.Counter(bo[1]);paid=lambda c:sum(c[k]for k in (48,49,50,176,177,178));assert paid(c0)-paid(c)==2112
        out='LiveConv_'+r['file'];Path(out).write_bytes(raw);q=dict(profile=r['profile'],file=out,source_sha256=r['sha256'],sha256=splice.digest(raw),ops=h[4],width=h[1],bits=h[2],static_paid=paid(c),old_static_paid=paid(c0),checked_operand_streams=18,offsets=pos,official=False);result.append(q);print(q,flush=True)
        Path('fused502_receipt.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':
    assert len(sys.argv)==2,'usage: python fuse502.py exact_PR502.zip'
    with zipfile.ZipFile(sys.argv[1]) as z:main(z)
