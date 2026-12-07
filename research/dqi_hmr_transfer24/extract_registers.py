"""Regenerate archived qid.bin / bid.bin from the pinned parent KMB."""
import struct, hashlib, sys
from pathlib import Path
path = Path(sys.argv[1])
with path.open("rb") as f:
    assert hashlib.file_digest(f,"sha256").hexdigest()=="fe62ecc92e62ffe1b37388d031cd1b5be199cc88c28450fdbd7bfe09782190bb"
with path.open("rb") as f:
    f.seek(104)
    regs={}
    while True:
        k,n=struct.unpack("<QQ",f.read(16))
        if k: break
        b=f.read(n)
        a,c=struct.unpack_from("<II",b)
        nm=b[8:8+a].decode()
        ids=struct.unpack_from("<"+"I"*c,b,8+a)
        assert nm not in regs
        regs[nm]=ids
    assert len(regs)==4165
for prefix,n,name in [("S",70,"qid.bin"),("E",4095,"bid.bin")]:
    Path(name).write_bytes(b"".join(struct.pack("<12I",*regs[f"{prefix}{i}"]) for i in range(n)))
