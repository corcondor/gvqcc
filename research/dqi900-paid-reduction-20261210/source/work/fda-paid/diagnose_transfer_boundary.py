"""Measure the original #663 boundary on previously failed full-circuit lanes."""
import base64
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys
import numpy as np

HERE=Path("work/fda-paid").resolve()
sys.path[:0]=[str(HERE),str(HERE.parent/"dqi-315072"),str(HERE.parent/"dqi-315072"/"rebase")]
from importlib.util import module_from_spec,spec_from_file_location
PROJECT=Path("C:/Users/81808/Documents/Codex/2026-12-09/referenced-chatgpt-conversation-this-is-an-4")
base=PROJECT/"work/guarded-uncompute/prior"
sys.path.insert(0,str(base))
spec=spec_from_file_location("measure",base/"measure.py")
measure=module_from_spec(spec)
sys.modules["measure"]=measure
spec.loader.exec_module(measure)
from phase_projection import BOUNDARIES, bind, read_shared_parent, Tape, PARENT
from replay659 import Circuit,Piece,Ops,small,tape_digest,FoldedRuntime,BODY_SHA,sha
from publish_projection import BRANCH,REPO,gh,publish
import mmap

X=(76,145,271,503,427,106,822,497,829,632,640,666)
Y=(54,151,121,83,243,48,328,232,287,188,97,215)
Z=(223,448,349,320,325,119,590,783,401,416,345,591)
F=261
ENTRY=32648677
CONSUME=32828167
ARCHIVE=Path("outputs/GVQCC_900Q_7c92559a.kmb.zst")
BODY=Path("C:/Users/81808/Documents/Codex/2026-12-07/referenced-chatgpt-conversation-this-is-an/work/315792-rebuild/stream/chart_seam/reuse_build/parent_ledger_alias.kmb")
LOG=Path("work/fda-paid/compact659-selected/two.log")

def failures():
    prior="receipts/measurement-transfer-6c58e9ba/official-error-pairs.json"
    source=gh(f"contents/{BRANCH}/{prior}?ref={BRANCH}")
    evidence=json.loads(base64.b64decode(source["content"]))
    if evidence["parent_sha256"]!=PARENT or evidence["summary"]["transport_new_value"]!=49:
        raise ValueError("wrong official witness record")
    return evidence["rows"]

def instrument(t,alias,parent,offsets,wiresets):
    from types import SimpleNamespace
    cuts=t.geometry([0,*offsets])
    parts=list(parent.pieces[:-1])
    start=0
    next_wire=parent.num_qubits
    records=[]
    for stop,wires in zip(offsets,wiresets,strict=True):
        parts.append(Piece("prefix quantum",tuple(t.planes[j][cuts[start][j-1]:cuts[stop][j-1]]
                                                for j in range(1,10)),False))
        emit=Ops()
        positions=[]
        for wire in wires:
            emit.op(33,wire,next_wire)
            positions.append(next_wire)
            next_wire+=1
        records.append(positions)
        parts.append(small("diagnostic copy",emit,False))
        start=stop
    depth=int(np.count_nonzero(t.ops[:start]==129))-int(np.count_nonzero(t.ops[:start]==1))
    if depth<0:
        raise ValueError("unbalanced prefix")
    tail=Ops()
    for _ in range(depth):
        tail.pop()
    parts.append(small("close source scope",tail,False))
    header=list(alias.h)
    header[1]=next_wire
    extended=SimpleNamespace(h=tuple(header),reg=alias.reg)
    return Circuit(extended,parts,{},width=parent.num_bits),records

def capture(source,circuit,runtime,registers,task):
    from folded_runtime import PackedMask
    row=task["transport"]
    s,m,_=measure.official.validate_registers(source,measure.SPEC)
    s,m=measure.km.array(s),measure.km.array(m)
    sy,mask,_=measure.ordinary(int(row["sample_seed"]))
    sim=runtime.Simulator(batch_size=256,debug_print=False,counting_operations=True,seed=int(row["measurement_seed"]))
    sim.use_same_registers_as(circuit)
    sim.write_across_shots(s,measure.bits_low_memory(sy,12))
    sim.write_across_shots(m,PackedMask(mask,12))
    sim.do(circuit)
    expanded=np.unpackbits(sim.q,axis=1,bitorder="little").astype(np.bool_)
    return [expanded[rows] for rows in registers]

def trace():
    tasks=failures()
    tape,alias,parent=read_shared_parent(ARCHIVE,LOG)
    if tape_digest(parent,alias)!=PARENT or sha(BODY)!=BODY_SHA:
        raise ValueError("probe parent SHA differs")
    with BODY.open("rb") as fp:
        raw=mmap.mmap(fp.fileno(),0,access=mmap.ACCESS_READ)
        decoder=Tape(raw,len(raw))
        bounds,_=bind(tape,decoder)
    start=bounds[0][0]-BOUNDARIES[0][0]
    offsets=[start+ENTRY,start+CONSUME+13,start+CONSUME+683]
    wiresets=(X+(F,),X+Y+Z+(F,),Y+Z+(F,))
    circuit,registers=instrument(tape,alias,parent,offsets,wiresets)
    runtime=FoldedRuntime(HERE/"native_multichart_gray.dll",circuit,scored_only=True,fuse_gray=True,extra_seams=True)
    result=[]
    with ThreadPoolExecutor(max_workers=2) as workers:
        for task,states in zip(tasks,workers.map(lambda c:capture(parent,circuit,runtime,registers,c),tasks),strict=True):
            early,late,final=states
            x,f=early[:12],early[12:]
            after_x,y,z,end_f=late[:12],late[12:24],late[24:36],late[36:]
            after_y,after_z,final_f=final[:12],final[12:24],final[24:]
            # The ledger encodes the first lane in the least-significant bit of byte 0.
            labels=lambda key:np.unpackbits(np.frombuffer(bytes.fromhex(task[key]["value_bits"]),dtype=np.uint8),
                                            bitorder="little").astype(np.bool_)
            for lane in np.flatnonzero(labels("transport")&~labels("guarded")):
                lane=int(lane)
                violations=dict(initial_fx=int((x[:,lane]&f[0,lane]).sum()),
                                copy_x_equals_z=int((after_x[:,lane]^z[:,lane]).sum()),
                                initial_x_equals_not_f_times_z=int((x[:,lane]^(z[:,lane]&~f[0,lane])).sum()),
                                phase_fy_equals_fz=int(((y[:,lane]^z[:,lane])&f[0,lane]).sum()),
                                middle_y=int((y[:,lane]^after_y[:,lane]).sum()),
                                middle_z=int((z[:,lane]^after_z[:,lane]).sum()),
                                flag_consistency=int(f[0,lane]!=end_f[0,lane] or f[0,lane]!=final_f[0,lane]))
                result.append(dict(salt=task["salt"],start=task["start"],lane=lane,flag=int(f[0,lane]),violations=violations))
    summary={key:sum(row["violations"][key]!=0 for row in result) for key in result[0]["violations"]}
    if len(result)!=49:
        raise ValueError("did not isolate all 49 new restored-value failures")
    payload=dict(parent=PARENT,cuts=offsets,new_errors=len(result),diagnostic_qubits=circuit.num_qubits,
                 bitmap_order="byte 0 contains lanes 0..7",
                 supersedes="71b782fa7b35faf0349635bdcd393e7c033b9b39 selected lanes from reversed bytes",
                 violations_by_input=summary,lanes=result)
    result_files={"receipts/measurement-transfer-6c58e9ba/boundary-audit.json":
                  (json.dumps(payload,indent=2)+"\n").encode("utf-8")}
    if "__PROBE_SOURCE__" in globals():
        result_files["source/work/fda-paid/diagnose_transfer_boundary.py"]=__PROBE_SOURCE__.encode("utf-8")
    published=publish(result_files)
    print("BOUNDARY_AUDIT_CORRECTED",json.dumps(dict(sha=published["commit"],violations=summary,
             flag0=sum(row["flag"]==0 for row in result),flag1=sum(row["flag"]==1 for row in result))),flush=True)

if __name__=="__main__": trace()
