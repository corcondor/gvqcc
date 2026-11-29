"""Extract a pinned classical selector emitter without requiring a full raw tape.

The generated object is an actual 0Q classical KMB program. The tiny input
contains only compiler metadata; it is never represented as a decoder. The
original selector logic, field constants and anchor order are retained.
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
import zstandard as zstd
from sparse_guard import serialize

ROOT=Path(__file__).resolve().parent
CANONICAL='a7eeda2984c1dc3dedf8707f48ddd8984fcfd7962feda2be8c59f03a316c0cf0'
CANONICAL_ANCHORS=[3187,3110,1655,599,2741,3191,337,3527,36,409,960,1297]

WRITER=r'''{
 (void)p; ostream&o=cout; o.write(r.data,16);
 U h[4]={2,0,B,0};o.write((char*)h,16);
 L c[9]={ops.size(),0,0,0,a8.size(),a9.size(),0,0,0};o.write((char*)c,72);
 auto pkt=[&](L t,const char*d,L n){o.write((char*)&t,8);o.write((char*)&n,8);if(n)o.write(d,n);};
 pkt(1,(char*)ops.data(),ops.size());for(L t=2;t<=7;t++)pkt(t,nullptr,0);
 pkt(8,(char*)a8.data(),4*a8.size());pkt(9,(char*)a9.data(),4*a9.size());
 pkt(10,nullptr,0);L zero=0;pkt(11,(char*)&zero,8);assert(o.good());
 cerr<<"selector_only_ops "<<ops.size()<<" bits "<<B<<"\n";
}'''

def replace_writer(text):
    marker='void write(Reader&r,string p,U B)'
    assert text.count(marker)==1
    start=text.index('{',text.index(marker));depth=1;end=start+1
    while depth:
        depth+=(text[end]=='{')-(text[end]=='}');end+=1
    return text[:start]+WRITER+text[end:]

def compiler_flags(compiler):
    target=Path(compiler).parent.parent/'x86_64-w64-mingw32/include'
    if os.name!='nt' or not target.is_dir():return []
    base=Path(compiler).parent.parent/'lib/gcc/x86_64-w64-mingw32'
    versions=sorted(p for p in base.iterdir() if (p/'include/c++').is_dir());assert versions
    base=versions[-1]
    dirs=[base/'include/c++',base/'include/c++/x86_64-w64-mingw32',base/'include/c++/backward',
          base/'include',base/'include-fixed',target]
    return ['-nostdinc']+[a for p in dirs for a in ('-isystem',str(p))]

def emit(source_path,header_path,coeff_path,output,expected=CANONICAL,anchors=12):
    raw=Path(source_path).read_bytes();assert hashlib.sha256(raw).hexdigest()==expected
    out=Path(output);assert not out.exists();partial=out.with_name(out.name+'.partial');assert not partial.exists()
    work=ROOT/'donor_work/selector-program';work.mkdir(parents=True,exist_ok=True)
    text=replace_writer(raw.decode())
    if expected==CANONICAL:
        # std::shuffle is implementation-dependent. Freeze the published Linux
        # build's exact anchor sequence instead of silently changing candidates
        # on Windows; see pr392_reproduction/hybrid1024_top8_safe.build.log.
        start=text.index('vector<int> indices(N);')
        end=text.index('assert(NA<=12);',start)+len('assert(NA<=12);')
        text=text[:start]+'vector<int> indices={'+','.join(map(str,CANONICAL_ANCHORS))+'};assert(NA<=12);'+text[end:]
    pattern=r'assert\(r\.Q==900&&r\.B==796001&&r\.counts\[0\]==(\d+)&&r\.counts\[1\]==317958\);'
    matches=re.findall(pattern,text);assert len(matches)==1
    text=re.sub(pattern,'assert(r.Q==900&&r.B==796001&&r.counts[0]==4&&r.counts[1]==0);',text)
    if os.name=='nt':
        text='#include <io.h>\n#include <fcntl.h>\n'+text
        text=text.replace('int main(int argc,char**argv){','int main(int argc,char**argv){_setmode(_fileno(stdout),_O_BINARY);')
    header=Path(header_path).read_text()
    for line in ('#include <fcntl.h>','#include <sys/mman.h>','#include <sys/stat.h>','#include <unistd.h>'):
        header=header.replace(line,'')
    header=header.replace('struct Reader {char*data;','struct Reader {vector<char>storage;char*data;')
    old=r'int fd=open\(p\.c_str\(\),O_RDONLY\);.*?close\(fd\);'
    assert len(re.findall(old,header))==1
    header=re.sub(old,'ifstream file(p,ios::binary);assert(file);storage.assign(istreambuf_iterator<char>(file),{});size=storage.size();data=storage.data();',header)
    (work/'native.hpp').write_text(header,encoding='utf-8')
    (work/'emit.cpp').write_text(text,encoding='utf-8')
    fixture=work/'metadata-only.kmb'
    fixture.write_bytes(serialize([(17,(899,),0,0),(17,(899,),0,0),
                                   (66,(),796000,0),(66,(),796000,0)],900,796001))
    compiler=shutil.which('g++');assert compiler
    exe=work/('emit.exe' if os.name=='nt' else 'emit')
    subprocess.run([compiler,*compiler_flags(compiler),'-O2','-std=c++17',str(work/'emit.cpp'),'-o',str(exe)],check=True)
    sha=hashlib.sha256();nbytes=0;head=bytearray()
    with partial.open('wb') as f,zstd.ZstdCompressor(level=3).stream_writer(f,closefd=False) as sink:
        proc=subprocess.Popen([str(exe),str(fixture),str(Path(coeff_path).resolve()),'-',str(anchors)],
                              stdout=subprocess.PIPE,stderr=subprocess.PIPE)
        while block:=proc.stdout.read(4*1024*1024):
            sha.update(block);nbytes+=len(block);head.extend(block[:max(0,104-len(head))]);sink.write(block)
        stderr=proc.stderr.read().decode(errors='replace');code=proc.wait()
    log='selector392-emitter.log' if expected==CANONICAL else 'selector-program-emitter.log'
    (ROOT/'logs'/log).write_text(stderr.replace('\r\n','\n'),encoding='utf-8',newline='\n')
    assert code==0,stderr
    version,q,b,nregs,*counts=struct.unpack_from('<4I9Q',head,16)
    assert (version,q,nregs)==(2,0,0) and counts[1:4]==[0,0,0]
    partial.rename(out)
    result=dict(kind='classical selector program, not a whole decoder',source_sha256=expected,
        source_original_input_ops=int(matches[0]),anchors=anchors,instructions=counts[0],
        qubits=q,bits=b,static_paid=0,raw_bytes=nbytes,raw_sha256=sha.hexdigest(),
        physical_entry=dict(cut=391392924,outer_scope_bit=692730,normal=154959,
                            ell=693595,best_count=693607,slope=693619),
        full_circuit_emitted=False,official_score_claimed=False)
    if expected==CANONICAL:result['published_anchor_order']=CANONICAL_ANCHORS
    Path(str(out)+'.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    return result

def main():
    p=argparse.ArgumentParser();p.add_argument('source');p.add_argument('header');p.add_argument('coeff')
    p.add_argument('output');p.add_argument('--anchors',type=int,default=12);a=p.parse_args()
    print(json.dumps(emit(a.source,a.header,a.coeff,a.output,anchors=a.anchors),indent=2))

if __name__=='__main__':main()
