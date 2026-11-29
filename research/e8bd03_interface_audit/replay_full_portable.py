"""Stream a pinned compressed full KMB into the public C++ evaluator in RAM.

Portable 8x64-bit lanes replace only AVX512 intrinsics. No multi-GB raw file
is expanded. This remains an independent C++ replay, not official SDK scoring.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess
import time
import zipfile
from emit_selector_program import compiler_flags
from stream_joint_splice import source

ROOT=Path(__file__).resolve().parent;WORK=ROOT/'donor_work/full-portable'
VECTOR=r'''
struct V { uint64_t v[8]{};uint64_t&operator[](int i){return v[i];}const uint64_t&operator[](int i)const{return v[i];}
V&operator^=(V b){for(int i=0;i<8;i++)v[i]^=b[i];return *this;}
V&operator&=(V b){for(int i=0;i<8;i++)v[i]&=b[i];return *this;}
V&operator|=(V b){for(int i=0;i<8;i++)v[i]|=b[i];return *this;}};
inline V operator^(V a,V b){return a^=b;}inline V operator&(V a,V b){return a&=b;}
inline V operator|(V a,V b){return a|=b;}inline V operator~(V a){for(int i=0;i<8;i++)a[i]=~a[i];return a;}
inline L pop(V a){L n=0;for(int i=0;i<8;i++)n+=__builtin_popcountll(a[i]);return n;}
'''


def build():
    WORK.mkdir(parents=True,exist_ok=True);donor=ROOT.parent/'pr392_reproduction'
    header=(donor/'native.hpp').read_text()
    for line in ('#include <fcntl.h>','#include <sys/mman.h>','#include <sys/stat.h>','#include <unistd.h>'):
        header=header.replace(line,'')
    header=header.replace('struct Reader {char*data;','struct Reader {vector<char>storage;char*data;')
    read=r'''(void)p;cin.read((char*)&size,8);assert(cin);storage.resize(size);data=storage.data();
L pos=0;while(pos<size){L n=min(L(64)<<20,size-pos);cin.read(data+pos,n);assert(cin);pos+=n;}
cerr<<"loaded "<<size<<" bytes\n";'''
    pattern=r'int fd=open\(p\.c_str\(\),O_RDONLY\);.*?close\(fd\);'
    assert len(re.findall(pattern,header))==1;header=re.sub(pattern,lambda _:read,header)
    (WORK/'native.hpp').write_text(header)
    cpp=(donor/'audit_counts.cpp').read_text().replace('#include <immintrin.h>','')
    start=cpp.index('using V=');end=cpp.index('struct Result',start)
    cpp=cpp[:start]+VECTOR+cpp[end:]
    if os.name=='nt':
        cpp='#include <io.h>\n#include <fcntl.h>\n'+cpp
        cpp=cpp.replace('int main(int argc,char**argv){','int main(int argc,char**argv){_setmode(_fileno(stdin),_O_BINARY);')
    (WORK/'replay.cpp').write_text(cpp)
    compiler=shutil.which('g++');assert compiler
    exe=WORK/('replay.exe' if os.name=='nt' else 'replay')
    subprocess.run([compiler,*compiler_flags(compiler),'-O3','-fmax-errors=3','-std=c++17',str(WORK/'replay.cpp'),'-o',str(exe)],check=True)
    return exe


def panels(archive):
    paths=[]
    with zipfile.ZipFile(archive) as z:
        for fresh in (False,True):
            for name in ('panel0','panel4','zero_panel','batch165_panel'):
                member=name+'.fresh.bin' if fresh else 'panels/'+name+'.bin'
                raw=z.read(member);paths.append((member,raw))
    combined=WORK/'panels.bin';count=sum(struct.unpack_from('<I',r)[0] for n,r in paths)
    combined.write_bytes(struct.pack('<I',count)+b''.join(r[4:] for n,r in paths))
    return combined,[(n,hashlib.sha256(r).hexdigest()) for n,r in paths]


def main():
    p=argparse.ArgumentParser();p.add_argument('kmb');p.add_argument('raw_bytes',type=int)
    p.add_argument('sha256');p.add_argument('sources_zip');p.add_argument('out',type=Path);a=p.parse_args()
    exe=build();panel,hashes=panels(a.sources_zip);a.out.parent.mkdir(parents=True,exist_ok=True)
    log=a.out.with_suffix('.log');start=time.time();sha=hashlib.sha256();written=0
    with log.open('wb') as err,a.out.with_suffix('.stdout.log').open('wb') as out:
        proc=subprocess.Popen([str(exe),'-',str(panel),str(a.out)],stdin=subprocess.PIPE,stdout=out,stderr=err)
        proc.stdin.write(struct.pack('<Q',a.raw_bytes))
        try:
            with source(a.kmb) as src:
                while block:=src.read(4*1024*1024):
                    sha.update(block);written+=len(block);proc.stdin.write(block)
            proc.stdin.close()
            assert written==a.raw_bytes and sha.hexdigest()==a.sha256
            rc=proc.wait();assert rc==0,(rc,log.read_text(errors='replace'))
        finally:
            if proc.poll() is None:proc.terminate();proc.wait()
    receipt=dict(scope='Independent portable C++ full KMB replay; not official SDK score',
        kmb_raw_sha256=sha.hexdigest(),raw_bytes=written,panels=hashes,
        output_sha256=hashlib.sha256(a.out.read_bytes()).hexdigest(),log=log.name,
        seconds=time.time()-start,official_score_claimed=False)
    a.out.with_suffix('.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt),flush=True)


if __name__=='__main__':main()
