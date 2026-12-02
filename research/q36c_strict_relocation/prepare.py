"""Recover only the exact public q36c DQI bytes; no Kaggle submission.
Donor: konradbhopenottaken/qcc-light-mu-selector-dqi v3, and
konradbhopenottaken/qcc-best-per-task-merge-lb-33-31051 v6.
Preserve original Syed Asad Ali, Atakan Aldemir, Team ThemBones,
Tony Li, Konrad and upstream credits / Apache-2.0 notices.
"""
import argparse, hashlib, shutil, struct, zipfile
from pathlib import Path

SHA = "3fb3bafb43fe78f55c2d3f8b8ca996dd20738f177992cef3fca227b481ffcc0f"
SIZE = 1014609960
MAGIC = bytes.fromhex("d750c7d5c329d326e3cc9f6834f2b8bf")

def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def validate(p):
    if p.stat().st_size != SIZE or sha(p) != SHA:
        return False
    with p.open("rb") as f:
        h = struct.unpack("<16s4I9Q", f.read(104))
    assert h[0] == MAGIC and h[1] == 2 and h[2] == 900 and h[5] == 132046043
    return True

def acquire(source, target, depth=0):
    import gzip, lzma
    if target.exists():
        if validate(target):
            return
        raise ValueError("existing target has wrong SHA")
    if depth > 3:
        raise ValueError("archive nesting limit")
    if source.is_file() and validate(source):
        shutil.copyfile(source, target)
        assert validate(target)
        return
    if source.is_dir():
        for f in sorted(source.rglob("*")):
            if not f.is_file() or not any(x in f.name.lower() for x in ("dqi","submission","output",".zip",".zst",".gz",".xz",".kmb")):
                continue
            try:
                acquire(f,target,depth+1)
                return
            except (ValueError,OSError,zipfile.BadZipFile) as exc:
                print("source rejected",f.name,str(exc),flush=True)
        raise ValueError("exact donor absent from directory")
    if source.suffix.lower() in (".zst",".gz",".xz"):
        tmp=target.with_name("decoded-"+str(depth)+".kmb")
        try:
            if source.suffix.lower()==".zst":
                import zstandard as zstd
                with source.open("rb") as f, zstd.ZstdDecompressor().stream_reader(f) as g, tmp.open("wb") as h:
                    shutil.copyfileobj(g,h,4*1024*1024)
            else:
                open_compressed = lzma.open if source.suffix.lower() == ".xz" else gzip.open
                with open_compressed(source,"rb") as f,tmp.open("wb") as h:
                    shutil.copyfileobj(f,h,4*1024*1024)
            if validate(tmp):
                tmp.replace(target)
                return
        finally:
            tmp.unlink(missing_ok=True)
        raise ValueError("compressed file does not match exact SHA")
    if not zipfile.is_zipfile(source):
        raise ValueError("not the pinned KMB or donor archive")
    with zipfile.ZipFile(source) as z:
        print("archive",source.name,"entries",[(x.filename,x.file_size) for x in z.infolist()[:50]],flush=True)
        for idx,info in enumerate(z.infolist()):
            if info.is_dir() or info.file_size > 1_300_000_000:
                continue
            name=Path(info.filename).name
            suffix=Path(name).suffix.lower()
            if info.file_size!=SIZE and suffix not in (".zip",".zst",".gz",".xz",".kmb"):
                continue
            tmp=target.with_name("nested-"+str(depth)+"-"+str(idx)+suffix)
            try:
                with z.open(info) as f,tmp.open("wb") as g:
                    shutil.copyfileobj(f,g,4*1024*1024)
                if validate(tmp):
                    tmp.replace(target)
                    return
                if suffix in (".zip",".zst",".gz",".xz"):
                    try:
                        acquire(tmp,target,depth+1)
                        return
                    except (ValueError,OSError,zipfile.BadZipFile) as exc:
                        print("nested source rejected",name,str(exc),flush=True)
                elif suffix==".kmb":
                    print("wrong KMB hash",sha(tmp),tmp.stat().st_size,flush=True)
            finally:
                tmp.unlink(missing_ok=True)
    raise ValueError("exact 3fb3bafb circuit absent; no substitute")

def tables(out):
    import numpy as np
    a = [1]
    for _ in range(4094):
        x = a[-1] << 1
        a.append(x ^ 0x1053 if x & 4096 else x)
    assert len(set(a)) == 4095 and (a[-1] << 1) ^ 0x1053 == 1
    # Independent GF(4096) model from PR182, not native KickMix.
    # Exact field representation must also be checked against native runtime in official verification.
    np.savetxt(out/"antilog.txt", a, fmt="%d")
    k = np.arange(36,dtype=float)
    off = np.sqrt(k[1:]*(4095-k[1:]+1))
    d = (4096-2*2016)/np.sqrt(2016*(4096-2016))
    _, eig = np.linalg.eigh(np.diag(k*d)+np.diag(off,1)+np.diag(off,-1))
    p = eig[:,-1]**2
    np.savetxt(out/"weights.txt", p/p.sum(), fmt="%.18g")

def main():
    p=argparse.ArgumentParser()
    p.add_argument("source",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    target=a.out/"dqi.kmb"
    acquire(a.source,target)
    tables(a.out)
    print("EXACT_Q36C",sha(target),target.stat().st_size,flush=True)
if __name__=="__main__":
    main()
