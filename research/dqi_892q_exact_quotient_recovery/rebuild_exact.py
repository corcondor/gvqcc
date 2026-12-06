#!/usr/bin/env python3
# Research-only physical rewrite. Preserve upstream LICENSE and NOTICE.
import hashlib, mmap, struct, sys
PARENT='9ec1ce234b31545596a798f7413c12e0a0e229fff9e9dca669d4a18dd08d2a5d'
CHILD='b5f63e9880ece72b229ab161cf4e96c34492532cdbaaf9926fa88f3024d0ad8a'
A,B=11154086,11154098
def sha(path):
    with open(path,'rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def rebuild(src,dst):
    assert sha(src)==PARENT, 'wrong parent'
    with open(src,'rb') as f, mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as m:
        header=bytearray(m[:104]); chunks=[]; pos=104
        while pos<len(m):
            k,n=struct.unpack_from('<QQ',m,pos); pos+=16
            assert pos+n<=len(m); chunks.append((k,pos,n)); pos+=n
        rawpos,rawlen=next((p,n) for k,p,n in chunks if k==1)
        assert m[rawpos+A:rawpos+B]==bytes([50])*12
        start3=m[rawpos:rawpos+A].translate(bytes((i>>4)&3 for i in range(256))).count(b'\x03')
        for k,expected in [(2,[864]*12),(3,list(range(12,24))),(4,list(range(852,864)))]:
            p,n=next((p,n) for j,p,n in chunks if j==k)
            assert list(struct.unpack_from('<12I',m,p+4*start3))==expected
        for off in (32,40): struct.pack_into('<Q',header,off,struct.unpack_from('<Q',header,off)[0]-12)
        with open(dst,'wb') as out:
            out.write(header)
            for k,p,n in chunks:
                if k==1: lo,hi=A,B
                elif k in (2,3,4): lo,hi=4*start3,4*(start3+12)
                else: lo=hi=0
                out.write(struct.pack('<QQ',k,n-hi+lo))
                out.write(m[p:p+lo]); out.write(m[p+hi:p+n])
    assert sha(dst)==CHILD,'wrong child hash'
    print('Exact candidate SHA-256:',CHILD)
if __name__=='__main__':
    if len(sys.argv)!=3: raise SystemExit('usage: rebuild_exact.py full_allflags_jmin0.kmb candidate892.kmb')
    rebuild(*sys.argv[1:])
