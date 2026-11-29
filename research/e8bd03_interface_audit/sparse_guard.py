"""900Q sparse recurrence + fresh systematic Toeplitz phase suffix.

This is an executable seam component, not an unverified full-circuit splice.
Entry: 840 syndrome bits in S, all 60 workspace qubits clean, classical
phase_debt available after the last original HMR. Exit: all quantum values
restored, private coins zero, phase corrected by phase_debt * [hash(S)=0].
The caller must provide actual physical register indices and prove this entry.
"""
from __future__ import annotations
import io
import struct
import kickmix as km

MOD=0x1053
MAGIC=bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf')

def multiply(a,b):
    result=0
    while b:
        if b&1: result^=a
        a<<=1
        if a&4096:a^=MOD
        b>>=1
    return result

def recurrence_edges(s):
    edges=[]
    for j in range(69,1,-1):
        for constant,source in [(1301,j-1),(2602,j-2)]:
            for b in range(12):
                image=multiply(constant,1<<b)
                for t in range(12):
                    if image>>t&1:edges.append((s[12*source+b],s[12*j+t]))
    assert len(edges)==8228
    return edges

def serialize(gates,Q,B):
    cols={i:bytearray() for i in range(1,10)}
    for op,args,bit,cond in gates:
        cols[1].append(op)
        n=(op&48)>>4
        assert len(args)==n
        for tag,value in zip({0:(),1:(7,),2:(5,6),3:(2,3,4)}[n],args):
            assert 0<=value<Q
            cols[tag]+=struct.pack('<I',value)
        if op&64 and op&127 not in (6,7):
            assert 0<=bit<B
            cols[8]+=struct.pack('<I',bit)
        if op&128:
            assert (cond&0x7fffffff)<B
            cols[9]+=struct.pack('<I',cond)
    counts=[len(cols[1])]+[len(cols[i])//4 for i in (2,5,7,8,9)]+[0,0,0]
    out=io.BytesIO();out.write(MAGIC+struct.pack('<4I9Q',2,Q,B,0,*counts))
    for tag in range(1,12):
        value=cols[tag] if tag<10 else (struct.pack('<Q',0) if tag==11 else b'')
        out.write(struct.pack('<QQ',tag,len(value)));out.write(value)
    return out.getvalue()

def compile_guard(width=32,syndrome=None,workspace=None,phase_debt=0,coin_base=1):
    assert 24<=width<=62
    s=list(range(840)) if syndrome is None else list(syndrome)
    anc=list(range(840,900)) if workspace is None else list(workspace)
    assert len(s)==840 and len(anc)==60
    assert len(set(s+anc))==900 and set(s+anc)==set(range(900))
    assert phase_debt<coin_base and coin_base>=1
    g=[]
    def emit(op,*args,bit=0,cond=0):g.append((op,args,bit,cond))
    edges=recurrence_edges(s)
    for a,b in edges:emit(33,a,b)
    # Only the projection and phase gate depend on zero-shadow debt. The chart
    # and its inverse have identical unconditional physical order for all lanes.
    emit(129,cond=phase_debt)
    for j in range(839):emit(80,anc[0],bit=coin_base+j)
    m=840-width
    def twist():
        for i in range(width):
            for j in range(m):emit(161,s[width+j],s[i],cond=coin_base+i+m-1-j)
    twist()
    for i in range(width):emit(17,s[i])
    emit(49,s[0],s[1],anc[0])
    for j in range(1,width-2):emit(49,anc[j-1],s[j+1],anc[j])
    emit(32,anc[width-3],s[width-1])
    for j in reversed(range(width-2)):
        emit(80,anc[j],bit=coin_base+839)
        emit(160,anc[j-1] if j else s[0],s[j+1],cond=coin_base+839)
    for i in range(width):emit(17,s[i])
    twist()
    for j in range(840):emit(64,bit=coin_base+j)
    emit(1)
    for a,b in reversed(edges):emit(33,a,b)
    return serialize(g,900,coin_base+840),dict(width=width,quantum_width=900,
        exact_payload_bits=24,chart_cx_each_direction=len(edges),static_paid=width-2,
        instructions=len(g),collision_bound=f'2^-{width}',
        assumptions=['clean workspace','phase debt finalized before entry',
                     'fresh independent uniform HMR outcomes','nonzero syndrome fixed before fresh seed'])

def circuit(width=32,**kwargs):
    raw,info=compile_guard(width,**kwargs)
    return km.Circuit.from_file(io.BytesIO(raw),format='kmb'),raw,info
