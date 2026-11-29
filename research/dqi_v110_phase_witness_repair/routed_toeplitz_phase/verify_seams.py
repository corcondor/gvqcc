"""Positive and negative fixtures for the phase-only lifetime scans."""
import io
from pathlib import Path
import subprocess
import tempfile
import numpy as np
import kickmix as km
from sparse_guard import serialize

def g(op,*qs,bit=0,cond=0):return op,qs,bit,cond
TAIL=[g(80,8,bit=11)]
def kmb(t):return serialize(t+TAIL,9,12)
def run(t,q0,c0):
    c=km.Circuit.from_file(io.BytesIO(kmb(t)),format="kmb")
    s=km.Simulator(batch_size=128,seed=913,counting_operations=True)
    s.use_same_registers_as(c)
    q=km.array([km.q(i) for i in range(9)]);b=km.array([km.b(i) for i in range(12)])
    s.write_across_shots(q,q0);s.write_across_shots(b,c0)
    s.do(c)
    return [s.read_across_shots(q),s.read_across_shots(b),s.read_phase_flipped_across_shots()],s.operation_statistics().num_toffoli_like
def main():
    ccx=g(49,0,1,4); hmr=g(80,4,bit=3);diff=g(160,0,1,cond=3)
    outer=[g(129,cond=0)];pop=[g(1)]
    # Scope snapshot may be overwritten: the tap still lives in the original scope.
    inner=[g(129,cond=1),g(64,bit=1)]
    tap=g(144,4,cond=2)
    fixtures=[
        ("nested_phase",outer+[ccx]+inner+[tap]+pop+[ccx]+pop,
         outer+inner+[tap,g(160,0,1,cond=2)]+pop+pop,1,0),
        ("same_operands",[ccx,hmr],[hmr,diff],1,1),
        ("early_coin_changed_inputs",[ccx,g(17,0),ccx,g(17,1),hmr],
         [hmr,diff,g(17,0),diff,g(17,1)],0,1),
        ("classical_dest_read",[ccx,g(145,2,cond=3),g(17,0),hmr],None,0,0),
        ("reset_consumes_rng",[ccx,g(18,8),g(17,0),hmr],None,0,0),
        ("value_consumer",[ccx,g(33,4,5),hmr],None,0,0),
    ]
    rng=np.random.default_rng(9137)
    q0=rng.integers(0,2,(9,128)).astype(bool)
    c0=rng.integers(0,2,(12,128)).astype(bool)
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)/"case.kmb"
        for label,t,u,lifetime,early in fixtures:
            p.write_bytes(kmb(t))
            for exe,want in (("phase_lifetime",lifetime),("early_coin",early)):
                res=subprocess.run([str(Path(exe).resolve()),str(p)],check=True,capture_output=True)
                assert len(res.stdout.splitlines())==want,(label,exe,res.stdout,res.stderr)
            if u is not None:
                x,px=run(t,q0,c0);y,py=run(u,q0,c0)
                assert px>py and all(np.array_equal(a,b) for a,b in zip(x,y)),label
    print("Six seam census fixtures and all 384 matched native transformation lanes PASS")
if __name__=="__main__":main()
