import hashlib
import json
import mmap
from pathlib import Path
import struct
from zipfile import ZipFile
import numpy as np

FIRST = (54,151,121,83,243,48,328,232,287,188,97,215)
SECOND = (76,145,271,503,427,106,822,497,829,632,640,666)
THIRD = (223,448,349,320,325,119,590,783,401,416,345,591)
OP_HEAD = struct.Struct("<16s4I9Q")
PART = struct.Struct("<QQ")
COLUMNS = (2,3,4)

def read_chunks(raw,n,hashing,save):
    result=bytearray()
    while n:
        chunk=raw.read(min(4<<20,n))
        if not chunk:
            raise EOFError("incomplete KMB packet")
        hashing.update(chunk)
        if save:
            result.extend(chunk)
        n-=len(chunk)
    return result

def scan(raw):
    h=hashlib.sha256()
    header=raw.read(OP_HEAD.size)
    h.update(header)
    fields=OP_HEAD.unpack(header)
    cols = {}
    while True:
        hdr=raw.read(PART.size)
        if not hdr:
            break
        h.update(hdr)
        tag,n=PART.unpack(hdr)
        cols[tag]=read_chunks(raw,n,h,tag in COLUMNS)
    a,b,t=(np.frombuffer(cols[i],dtype="<u4") for i in COLUMNS)
    matches= {}
    common=lambda x,y: (((a==261)&(b==x))|((a==x)&(b==261)))&(t==y)
    for label,controls,targets in [("form",FIRST,SECOND),("consume",SECOND,THIRD)]:
        p=np.flatnonzero(common(controls[0],targets[0]))
        n = len(a)
        for i,(x,y) in enumerate(zip(controls,targets)):
            p=p[(p+i<n)]
            p=p[(common(x,y))[p+i]]
        matches[label]={"triple_lane_offsets":p.tolist(),"gates":12}
    return dict(sha256=h.hexdigest(),qubits=fields[2],classical_bits=fields[3],instructions=fields[5],anchors=matches)

if __name__=="__main__":
    body=Path("C:/Users/81808/Documents/Codex/2026-12-07/referenced-chatgpt-conversation-this-is-an/work/315792-rebuild/stream/chart_seam/reuse_build/parent_ledger_alias.kmb")
    targets=[]
    with body.open("rb") as f:
        r=scan(f)
        assert r["sha256"]=="a7aa01c6ec22b118ea73612180eb0bfb271d39fe9e0463e8f64d13738e66c571"
        targets.append(r)
        print("NORMALIZED",json.dumps(r),flush=True)
    with ZipFile("outputs/GVQCC_highscore_v2_fusion.zip") as z,z.open("dqi.kmb") as f:
        r=scan(f)
        assert r["sha256"].startswith("091097cf")
        targets.append(r)
        print("V2",json.dumps(r),flush=True)
