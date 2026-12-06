"""One additional zero-test cut with exact MBUC for all copied ancillas.

Apache-2.0; original implementation. Extends goodpjw2008's approximate cutoff
idea. After t ^= a (rather than t ^= a&b), HMR(t) needs Z(a), not CZ(a,b).
Changing the correction is exact for the modified computation, not a proof
that the truncated zero test equals the complete zero test.
"""
import hashlib,struct
from pathlib import Path
import numpy as np
from dqi_zero16_s21 import PARENT,SITE

CORRECTIONS={60140006:(85,300),60140010:(179,483),60140014:(189,355),
             60140018:(219,254),60140022:(26,471),60140026:(83,692),
             60140030:(7,337),60140034:(40,523)}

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
    types=np.frombuffer(packets[0][1],dtype=np.uint8).copy()
    n3=int(np.count_nonzero((types[:SITE]&0x30)==0x30))
    n2=int(np.count_nonzero((types[:SITE]&0x30)==0x20))
    assert types[SITE]==0x31;types[SITE]=0x21
    for packet,expected in ((1,40),(2,523),(3,7)):
        arr=np.frombuffer(packets[packet][1],dtype='<u4');assert arr[n3]==expected
        packets[packet]=(packet+1,np.delete(arr,n3).tobytes())
    oldtypes=np.frombuffer(packets[0][1],dtype=np.uint8)
    remove=[];insert=[];operands=[]
    for site,(a,b) in CORRECTIONS.items():
        assert types[site]==0xa0
        i2=int(np.count_nonzero((oldtypes[:site]&0x30)==0x20))
        i1=int(np.count_nonzero((oldtypes[:site]&0x30)==0x10))
        assert np.frombuffer(packets[4][1],dtype='<u4')[i2]==a
        assert np.frombuffer(packets[5][1],dtype='<u4')[i2]==b
        remove.append(i2);insert.append(i1);operands.append(a);types[site]=0x90
    for packet,operand in ((4,40),(5,7)):
        arr=np.frombuffer(packets[packet][1],dtype='<u4')
        arr=np.delete(arr,remove);arr=np.insert(arr,n2,np.uint32(operand))
        packets[packet]=(packet+1,arr.tobytes())
    arr=np.frombuffer(packets[6][1],dtype='<u4')
    packets[6]=(7,np.insert(arr,insert,np.array(operands,dtype='<u4')).tobytes())
    packets[0]=(1,types.tobytes())
    counts[1]-=1;counts[2]+=1-len(remove);counts[3]+=len(remove)
    prefix=bytearray(data[:start]);struct.pack_into('<9Q',prefix,32,*counts)
    with Path(destination).open('wb') as f:
        f.write(prefix)
        for tag,payload in packets:f.write(struct.pack('<2Q',tag,len(payload)));f.write(payload)
    with Path(destination).open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
    return dict(parent_sha256=PARENT,child_sha256=h,cut_site=SITE,cut_position=16,
                parent_gate='CCX q40 q523 q7',child_gate='CX q40 q7',
                correction_sites=list(CORRECTIONS),correction_count=len(CORRECTIONS))

if __name__=='__main__':
    import sys,json
    print(json.dumps(build(*sys.argv[1:]),indent=2))
