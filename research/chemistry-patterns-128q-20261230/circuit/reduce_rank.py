"""Find a final three-column block with at most 72 independent rows."""
from pathlib import Path
from compiler import add, bits
import hashlib,json,subprocess,os


def seek(st,terms,drop):
    # Reuse the linear restrictions computed by bridge.remove.
    rows,changes,rem,dep=st
    assert len(dep)==22 and len(rem)==27
    def correction(mask):
        t=[0]*30
        for j in bits(mask):
            term=terms[j//2]
            for d in bits(term[-1]):
                t[d]^=term[2*(j%2)]
        assert not any(t[i] for i in drop) and not any(a&3 for a in t)
        return [t[i] for i in rem]
    free=[correction(mask) for mask in dep]
    matrices=free+rows
    payload='\n'.join(' '.join(str(sum(((v>>y)&1)<<i for i,v in enumerate(m))) for m in matrices) for y in range(2,76))+'\n'
    key=hashlib.sha256(payload.encode()).hexdigest()
    archive=Path(os.getenv("CHEM_CERT",str(Path(__file__).with_name("witnesses.json"))))
    records=json.loads(archive.read_text()) if archive.exists() else {}
    if key not in records:
        exe=os.getenv("CHEM_SEEK")
        if not exe:
            raise RuntimeError("Build seek.cpp and set CHEM_SEEK and CHEM_CERT for a new table")
        result=subprocess.run([exe,'13000000'],input=payload,text=True,capture_output=True)
        if result.returncode not in (0,1):
            raise ValueError(result.stderr)
        records[key]=[int(v) for v in result.stdout.split()] if result.returncode==0 else []
        archive.write_text(json.dumps(records,indent=1,sort_keys=True)+'\n')
        print('search',key[:12],records[key],flush=True)
    witness=records[key]
    if not witness:
        return None
    step,*vals=witness
    assert len(vals)==3 and all(0<=v<(1<<22) for v in vals)
    for k,v in enumerate(vals):
        mask=0
        for j in bits(v):
            mask^=dep[j]
        for j in bits(mask):
            changes[j//2][2*(j%2)+1]^=1<<k
        rows[k]=[x^y for x,y in zip(rows[k],correction(mask))]
    table={}
    for r in rows:
        for v in r:
            add(table,v)
    assert len(table)<=72
    return rows,changes,rem,dict(payload_sha256=key,step=step,rank=len(table))
