"""Mixed affine/quadratic address tiles under the existing ANGLE XOR ABI."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sys

import kickmix as km
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"dqi889-loewner-chart-20261211"/"physical"))
import generate as gates


def tiles(table, low_bits):
    stride=1<<low_bits
    for start in range(0,len(table),stride):
        values=table[start:start+stride]
        if low_bits==1:
            yield values[0],values[1]^values[0]
        else:
            a,b,c,d=values
            yield a,a^b,a^c,a^b^c^d


def compile_table(table,address,width,low_bits,branch=None):
    groups=list(tiles(table,low_bits))
    if branch is not None:
        groups=[g if bool(g[-1])==branch else (0,)*4 for g in groups]
    output_base=address
    work0=address+width
    stack=list(range(work0,work0+address-low_bits-1))
    paid_feature=low_bits==2 and any(g[3] for g in groups)
    feature=work0+len(stack)
    active=np.concatenate(([0],np.cumsum([any(g) for g in groups])))
    tape=[]

    def payload(index,parent):
        const,*terms=groups[index]
        for bit in gates.bit_ids(const):
            gates.cx(tape,parent,output_base+bit)
        for term,wire in zip(terms,[0,1,feature][:len(terms)],strict=True):
            if term:
                gates.spread_product(tape,parent,wire,term<<output_base)

    def visit(lo,hi,bit,depth,parent=None):
        if hi-lo==1:
            payload(lo,parent)
            return
        mid=(lo+hi)//2
        lower=active[mid]>active[lo]
        upper=active[hi]>active[mid]
        if not lower and not upper:
            return
        if parent is None:
            if upper:
                visit(mid,hi,bit-1,depth+1,bit)
            if lower:
                gates.x_const(tape,bit,1)
                visit(lo,mid,bit-1,depth+1,bit)
                gates.x_const(tape,bit,1)
            return
        child=stack[depth-1]
        gates.ccx(tape,parent,bit,child)
        if upper:
            visit(mid,hi,bit-1,depth+1,child)
        if lower:
            gates.cx(tape,parent,child)
            visit(lo,mid,bit-1,depth+1,child)
            gates.cx(tape,parent,child)
        gates.ccx(tape,parent,bit,child)

    if paid_feature:
        gates.ccx(tape,0,1,feature)
    visit(0,len(groups),address-1,0)
    if paid_feature:
        gates.ccx(tape,0,1,feature)
    stats=dict(affine_nonzero=sum(any(g) and not g[-1] for g in groups) if low_bits==2 else None,
               quadratic_nonzero=sum(bool(g[-1]) for g in groups) if low_bits==2 else None,
               paid=sum(g.startswith("CCX ") for g in tape),instructions=len(tape))
    return tape,feature+int(paid_feature),stats


def write_kmb(path,tape,address,words,brot,qubits):
    kmx=path.with_suffix(".kmx")
    registers = [("selection",range(address))]
    registers += [(f"word_{i}",range(address+i*brot,address+(i+1)*brot)) for i in range(words)]
    registers += [("work",range(address+words*brot,qubits))]
    with kmx.open("w",encoding="ascii",newline="\n") as out:
        for i,(name,wires) in enumerate(registers):
            if not wires:
                continue
            out.write(f'REGISTER r{i} "{name}"\n')
            out.writelines(f"APPEND_TO_REGISTER q{q} r{i}\n" for q in wires)
        out.writelines(tape)
    circuit=km.Circuit.from_file(kmx,format="kmx")
    circuit.to_file(path,format="kmb")
    kmx.unlink()
    return circuit


def dirty_test(circuit, table, address, width, seed):
    size=len(table)
    rng=np.random.default_rng(seed)
    q=km.array([km.q(i) for i in range(circuit.num_qubits)])
    sim=km.Simulator(size,seed=seed,counting_operations=True)
    sim.use_same_registers_as(circuit)
    state=np.zeros((circuit.num_qubits,size),dtype=bool)
    state[:address]=((np.arange(size)[None,:]>>np.arange(address)[:,None])&1).astype(bool)
    state[address:address+width]=rng.integers(0,2,size=(width,size),dtype=np.uint8).astype(bool)
    want=state.copy()
    want[address:address+width]^=np.asarray(
        [[bool(word>>j&1) for word in table] for j in range(width)],dtype=bool)
    sim.write_across_shots(q,state)
    sim.do(circuit)
    assert np.array_equal(sim.read_across_shots(q),want)
    assert not np.any(sim.read_phase_flipped_across_shots())
    sim.do(circuit)
    assert np.array_equal(sim.read_across_shots(q),state)
    assert not np.any(sim.read_phase_flipped_across_shots())


def main():
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("validator_root",type=Path)
    cli.add_argument("factorization",type=Path)
    cli.add_argument("out",type=Path)
    a=cli.parse_args()
    sys.path.insert(0,str(a.validator_root/"verifiers"))
    from dfthcsos import verify
    from dfthcsos.scoreinfra import circuits

    a.out.mkdir(parents=True,exist_ok=True)
    inputs=verify.load_inputs(a.factorization)
    baseline=circuits.read_circuit_family(a.factorization.parent)
    words,layout,paid=circuits.recover_words_from_circuits(
        baseline,num_vectors=inputs.num_vectors,num_angles=inputs.num_orbitals-1,
        seed=37,shots_per_address=2)
    with np.load(a.factorization,allow_pickle=False) as init:
        assert np.array_equal(words,init["angle_words"])
        edges=init["tree_edges"]
    metric=verify.evaluate_words(inputs,words,edges,layout.brot)
    base_res=verify.resource_costs(inputs,baseline,layout.brot,paid)
    count,chunk,brot=len(baseline),layout.batch_size,layout.brot
    address,width=len(layout.selection),chunk*brot
    padded=np.pad(words,((0,(1<<address)-len(words)),(0,count*chunk-words.shape[1])))
    previous=np.zeros((1<<address,chunk),dtype=padded.dtype)
    new_family,rows=[],[]
    for i in range(count):
        following=padded[:,i*chunk:(i+1)*chunk]
        packed=[sum(int(w)<<(k*brot) for k,w in enumerate(delta)) for delta in (following^previous)]
        previous=following
        single,_,single_stats=compile_table(packed,address,width,1)
        new,q,mixed=compile_table(packed,address,width,2)
        split_cost=sum(compile_table(packed,address,width,2,branch)[2]["paid"] for branch in (False,True))
        path=a.out/f"angle_k_{i}.kmb"
        circuit=write_kmb(path,new,address,chunk,brot,q)
        dirty_test(circuit,packed,address,width,37+i)
        dirty_test(circuit,packed,address,width,217+i)
        assert circuit.operation_statistics().num_toffoli_like==mixed["paid"]
        new_family.append(circuit)
        rows.append(dict(batch=i,shared=mixed,split_static_paid=split_cost,
                         one_bit_tiles_static_paid=single_stats["paid"],
                         sha256=sha256(path.read_bytes()).hexdigest(),qubits=q))
    recovered,other_layout,cost=circuits.recover_words_from_circuits(
        new_family,num_vectors=inputs.num_vectors,num_angles=inputs.num_orbitals-1,
        seed=217,shots_per_address=2)
    assert np.array_equal(recovered,words) and other_layout.brot==brot
    res=verify.resource_costs(inputs,new_family,brot,cost)
    receipt=dict(source_npz_sha256=sha256(a.factorization.read_bytes()).hexdigest(),
                 identical_angle_words=True,tested_dirty_inputs=(1<<address)*2,
                 loader_batches=count,baseline_resources=base_res,candidate_resources=res,
                 numerical_accuracy=metric,baseline_cost=verify.score_from_metrics(metric,base_res),
                 candidate_cost=verify.score_from_metrics(metric,res),batches=rows)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="ascii")
    print({k:receipt[k] for k in ("baseline_cost","candidate_cost","loader_batches","tested_dirty_inputs")})
    print("per-pass paid shared, split, one-bit",sum(r["shared"]["paid"] for r in rows),
          sum(r["split_static_paid"] for r in rows),sum(r["one_bit_tiles_static_paid"] for r in rows))


if __name__=="__main__":
    main()
