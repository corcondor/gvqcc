"""Extend goodpjw2008's public zero-test cutoff by one position.

Original small transformer under Apache-2.0, based on our s20 KMB transformer.
The probabilistic zero-test idea is goodpjw2008's; the position-16 suggestion
also appears in manwithacat's public discussion 761310. This is NOT an exact
gate identity. All register, measurement and other instruction bytes survive.
"""
import hashlib,struct
from pathlib import Path
import numpy as np

PARENT='6f78ecdd636051d4d2dd8f24aaece1d454eb220aaf0df2c1d64c3d96fe22081d'
SITE=60139978

def build(source,destination):
    data=Path(source).read_bytes();assert hashlib.sha256(data).hexdigest()==PARENT
    version,nq,nb,nreg=struct.unpack_from('<4I',data,16);assert (version,nq)==(2,900)
    counts=list(struct.unpack_from('<9Q',data,32));pos=104
    for _ in range(nreg):
        tag,length=struct.unpack_from('<2Q',data,pos);assert tag==0;pos+=16+length
    start=pos;packets=[]
    while pos<len(data):
        tag,length=struct.unpack_from('<2Q',data,pos)
        packets.append((tag,data[pos+16:pos+16+length]));pos+=16+length
    assert pos==len(data) and [t for t,_ in packets]==list(range(1,12))
    types=np.frombuffer(packets[0][1],dtype=np.uint8).copy();assert types[SITE]==0x31
    n3=int(np.count_nonzero((types[:SITE]&0x30)==0x30))
    n2=int(np.count_nonzero((types[:SITE]&0x30)==0x20))
    types[SITE]=0x21;packets[0]=(1,types.tobytes())
    for packet,expected in ((1,40),(2,523),(3,7)):
        arr=np.frombuffer(packets[packet][1],dtype='<u4');assert arr[n3]==expected
        packets[packet]=(packet+1,np.delete(arr,n3).tobytes())
    for packet,operand in ((4,40),(5,7)):
        arr=np.frombuffer(packets[packet][1],dtype='<u4')
        packets[packet]=(packet+1,np.insert(arr,n2,np.uint32(operand)).tobytes())
    counts[1]-=1;counts[2]+=1
    prefix=bytearray(data[:start]);struct.pack_into('<9Q',prefix,32,*counts)
    with Path(destination).open('wb') as f:
        f.write(prefix)
        for tag,payload in packets:f.write(struct.pack('<2Q',tag,len(payload)));f.write(payload)
    with Path(destination).open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
    return dict(parent_sha256=PARENT,child_sha256=h,operation_index=SITE,
                parent_gate='CCX q40 q523 q7',child_gate='CX q40 q7')

if __name__=='__main__':
    import sys,json
    print(json.dumps(build(*sys.argv[1:]),indent=2))
