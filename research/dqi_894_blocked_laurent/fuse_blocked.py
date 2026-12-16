"""Replace both exact #503 converter stages with blocked Laurent converters."""
import json, collections
from pathlib import Path
from fuse502 import replace,splice
def main():
    result=[]
    for r in json.loads(Path('fused502_receipt.json').read_text()):
        raw=Path(r['file']).read_bytes();assert splice.digest(raw)==r['sha256'];oldraw=raw;pos=[]
        for b in (0,1):
            raw,at=replace(raw,Path(f'liveconv_None_{b}.kmb').read_bytes(),Path(f'blocked_None_{b}.kmb').read_bytes());pos.append(at)
        h,pk,b=splice.parse(raw);ho,pko,bo=splice.parse(oldraw);assert [bytes(v)for k,v in pk if k==0]==[bytes(v)for k,v in pko if k==0]
        c=collections.Counter(b[1]);c0=collections.Counter(bo[1]);paid=lambda c:sum(c[k]for k in (48,49,50,176,177,178));assert paid(c0)-paid(c)==15792
        out='Blocked_'+r['file'];Path(out).write_bytes(raw);q=dict(profile=r['profile'],file=out,source_sha256=r['sha256'],sha256=splice.digest(raw),ops=h[4],width=h[1],bits=h[2],static_paid=paid(c),old_static_paid=paid(c0),checked_operand_streams=18,offsets=pos,official=False);result.append(q);print(q,flush=True)
        Path('blocked_full_receipt.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':main()
