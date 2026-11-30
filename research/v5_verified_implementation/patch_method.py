#!/usr/bin/env python3
"""Reproduce the exact lazy-decoding GrayTransport source change.
The pinned input is gray_joint_fused.cpp from the existing integrated sources ZIP.
No change to the anchor design, scoring, quantum gates or measurement semantics.
"""
import hashlib
from pathlib import Path
import sys
src=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(src).hexdigest()=="7e615e39ca3aa9da6aefccf4feb54da558de131636c8d635c26c53bea97ce6a4"
s=src.decode()
def replace(old,new,count):
    global s
    assert s.count(old)==count,(old,s.count(old))
    s=s.replace(old,new)
replace('sort_gray(first,n);for(int i=first;i<first+n;i++)for(int k=10;k>=0;k--)w.cx(WORD+12*i+k+1,WORD+12*i+k);};',
        'sort_gray(first,n);};\n auto decode_top=[&](int nt){for(int i=0;i<nt;i++)for(int k=10;k>=0;k--)w.cx(TOPW+12*i+k+1,TOPW+12*i+k);};',1)
replace('sort(0,ns);rank_select(ns,nt);','sort(0,ns);rank_select(ns,nt);decode_top(nt);',1)
replace('insert(WORD+12*(ns-1),nt);','insert(WORD+12*(ns-1),nt);decode_top(nt);',2)
# Diagnostic extension is disabled in the retained circuit (SMALL_ANCHORS=0).
replace(' cerr<<"new anchors "<<done<<"\\n";',' cerr<<"new anchors "<<done<<"\\n";\n int more=getenv("SMALL_ANCHORS")?atoi(getenv("SMALL_ANCHORS")):0;\n int visited=0,small=0;for(int anchor:extra_indices){if(find(indices.begin(),indices.end(),anchor)!=indices.end())continue;if(visited++<9+add2)continue;if(small>=more)break;search(anchor,NA+10+add2+small,64,1,false);small++;}\n cerr<<"small anchors "<<small<<"\\n";',1)
out=s.encode()
assert hashlib.sha256(out).hexdigest()=="7f1b148de50af1a6144b174c247e2b5bc226d9359196118638d49f1b11653d4d"
Path(sys.argv[2]).write_bytes(out)
