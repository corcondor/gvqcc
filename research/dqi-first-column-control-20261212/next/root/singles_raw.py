"""Test every unit amplitude from raw syndromes, with two masks of opposite expected phase."""
from regression import *
def run():
    path=HERE/'wr_full.kmb'
    circuit=km.Circuit.from_file(str(path),format='kmb')
    q,b,a=vd.validate_registers(circuit,spec)
    q=km.array(q);b=km.array(b);cl=km.array([km.b(49140)])
    def batch(start):
        # Each one-hot error is run twice. Flip just its corresponding public bit.
        indices=np.arange(start,min(49140,start+128))
        rng=np.random.default_rng(38120+start)
        M=rng.integers(0,4096,(len(indices),4095)).repeat(2,axis=0)
        pos=indices//12;val=1<<(indices%12)
        i=np.arange(len(pos))*2
        M[i,pos]&=~val;M[i+1,pos]|=val
        S=np.asarray([moments([EX[p]],[int(e)]) for p,e in zip(pos,val)]).repeat(2,axis=0)
        n=len(M);target=np.arange(n)%2==1
        sim=km.Simulator(batch_size=256,seed=start+20068,counting_operations=True)
        sim.use_same_registers_as(circuit)
        s0=vd.to_bits(np.pad(S,((0,256-n),(0,0))),12);b0=vd.to_bits(np.pad(M,((0,256-n),(0,0))),12)
        sim.write_across_shots(q,s0);sim.write_across_shots(b,b0);sim.do(circuit)
        return dict(pairs=len(pos),tested=n,phase_errors=int((target^sim.read_phase_flipped_across_shots()[:n]).sum()),
            syndrome_errors=int((sim.read_across_shots(q)^s0)[:,:n].any(axis=0).sum()),
            ancilla_errors=int(sim.read_across_shots(a)[:,:n].any(axis=0).sum()),
            mask_errors=int((sim.read_across_shots(b)^b0)[:,:n].any(axis=0).sum()),
            bit_errors=int(sim.read_across_shots(cl)[:,:n].any(axis=0).sum()))
    counts=Counter()
    for c in vd._run_parallel(batch,list(range(0,49140,128)),4):counts.update(c)
    out=dict(scope='Raw 70 syndromes. All 4095 positions x 12 unit amplitudes x 2 masks differing in the selected bit. Last batch padding excluded.',sha256=sha(path),counts=counts)
    print(out)
    (HERE/'wr_singles_raw.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()
