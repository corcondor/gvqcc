"""Minimize a native differential failure without admitting the compiler globally."""
import importlib.util
import json
from pathlib import Path
import subprocess
import numpy as np
import kickmix as km

ROOT=Path(__file__).resolve().parent
WORK=ROOT/'donor_work/pr388-integration'
spec=importlib.util.spec_from_file_location('donor_check',WORK/'check_native_padded.py')
D=importlib.util.module_from_spec(spec);spec.loader.exec_module(D)
EXE=WORK/('compact.exe' if __import__('os').name=='nt' else 'compact')
calls=0

def compare(gs):
    global calls
    calls+=1
    a,b=WORK/'diagnostic-before.kmb',WORK/'diagnostic-after.kmb'
    D.write(a,gs)
    with b.open('wb') as f:
        subprocess.run([str(EXE),str(a),'--emit'],stdout=f,stderr=subprocess.DEVNULL,check=True)
    qs=km.array([km.q(i) for i in range(D.Q)])
    bs=km.array([km.b(i) for i in range(D.B)])
    q0=np.array([[(i>>j)&1 if j<4 else 0 for i in range(128)] for j in range(D.Q)],dtype=bool)
    b0=np.array([[(i>>(j+4))&1 if j<3 else 0 for i in range(128)] for j in range(D.B)],dtype=bool)
    out=[]
    for p in (a,b):
        c=km.Circuit.from_file(p,format='kmb')
        s=km.Simulator(batch_size=128,seed=991,counting_operations=True)
        s.use_same_registers_as(c);s.write_across_shots(qs,q0);s.write_across_shots(bs,b0);s.do(c)
        out.append([s.read_across_shots(qs),s.read_across_shots(bs),s.read_phase_flipped_across_shots()])
    return [int(np.count_nonzero(a!=b)) for a,b in zip(*out)]

def units(gs):
    result=[];start=0;depth=0
    for i,g in enumerate(gs):
        if g[0]==129:depth+=1
        if g[0]==1:depth-=1
        if depth==0:result.append(gs[start:i+1]);start=i+1
    assert start==len(gs)
    return result

def removals(gs):
    stack=[];ranges=[]
    for i,g in enumerate(gs):
        if g[0]==129:stack.append(i)
        elif g[0]==1:ranges.append((stack.pop(),i+1))
        else:ranges.append((i,i+1))
    assert not stack
    return ranges

def main():
    gs=D.fixture(0,True)
    original=compare(gs);assert any(original)
    # A clean q4 RESET followed by HMR of arbitrary q2 already reproduces it.
    simple=[D.gate(18,4),D.gate(80,2,m=2)]
    if any(compare(simple)):gs=simple
    # Delta reduction removes complete scopes, so every candidate stays balanced.
    changed=True
    while changed:
        changed=False
        for lo,hi in removals(gs):
            cand=gs[:lo]+gs[hi:]
            errors=compare(cand)
            if errors[0] or errors[2]:
                gs=cand;changed=True;break
    before=D.read(WORK/'diagnostic-before.kmb')
    errors=compare(gs)
    before=D.read(WORK/'diagnostic-before.kmb')
    after=D.read(WORK/'diagnostic-after.kmb')
    result=dict(donor_pr=388,source_head='b7fe865b2a42b38362ed334dc702ca32f6f5944d',
                fixture=0,seed=991,shots=128,original_differences=original,
                reduced_differences=errors,before=before,after=after,calls=calls,
                scope='synthetic native differential diagnostic; no full decoder claim')
    global EXE
    original_exe=EXE
    EXE=WORK/('compact-fixed.exe' if __import__('os').name=='nt' else 'compact-fixed')
    result['reset_preserved_differences']=compare(gs)
    EXE=original_exe
    assert result['reset_preserved_differences']==[0,0,0]
    (ROOT/'compactor_native_diagnostic.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result),flush=True)

if __name__=='__main__':main()
