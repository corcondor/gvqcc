"""Native verification of the raw-to-right ABI and of the full DQI tape."""
from argparse import ArgumentParser
from hashlib import file_digest
from importlib.metadata import version
from pathlib import Path
import importlib.util
import json
import sys
import time

import kickmix as km
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"physical"))
import fixtures as ref

PANEL_SEED = 185629011
SALTS = (("", "default"),("notebook-verification","notebook-verification"))


def bits(words):
    words = np.asarray(words,dtype=np.uint16)
    return ((words[...,None] >> np.arange(12,dtype=np.uint16))&1).reshape(len(words),-1).T.astype(bool)


def wires(n, address):
    return km.array([address(j) for j in range(n)])


def count(z):
    return np.count_nonzero(np.any(z,axis=0)).item()


def digest(path):
    with path.open("rb") as f:
        return file_digest(f,"sha256").hexdigest()


def output(root,name,thing):
    (root/(name+".json")).write_text(json.dumps(thing,indent=2)+"\n",encoding="utf-8")


def probe_prefix(tape,out):
    import random
    rng = random.Random(PANEL_SEED)
    q=wires(889,km.q)
    c=km.Circuit.from_file(tape,format="kmb")
    initial,expect,weights,meta=[],[],[],[]
    for w in range(36):
        for mode in range(8):
            roots,values=ref.case(rng,w,mode)
            s=ref.moments(roots,values)
            P=ref.loc(roots)
            carrier=[ref.product(ref.peval(P,y),ref.inverse(ref.DELTA)) for y in ref.B]
            initial.append(s+[0]*5)
            expect.append(s[:35]+carrier+[35-w]+[0]*4)
            weights.append(w)
            meta.append({"weight":w,"mode":mode,"support":roots,"values":values})
    ix=[]
    a,b=bits(initial)[:889],bits(expect)[:889]
    for start in range(0,len(initial),64):
        sl=slice(start,min(start+64,len(initial)))
        n=sl.stop-sl.start
        sim=km.Simulator(batch_size=n,seed=9001+start,counting_operations=True)
        sim.use_same_registers_as(c)
        sim.write_across_shots(q,a[:,sl])
        sim.do(c)
        state=sim.read_across_shots(q)
        differences=state!=b[:,sl]
        phases=sim.read_phase_flipped_across_shots()
        for i in range(n):
            ix.append({**meta[start+i],
                       "u":bool(np.any(differences[:420,i])),
                       "carrier":bool(np.any(differences[420:840,i])),
                       "degree":bool(np.any(differences[840:846,i])),
                       "scratch":bool(np.any(differences[846:,i])),
                       "phase":bool(phases[i]),
                       "paid":sim.operation_statistics(shot_index=i).num_toffoli_like})
        print("prefix",start,n,sum(any(r[k] for k in ("u","carrier","degree","scratch","phase"))
              for r in ix[-n:]),flush=True)
    result={"kind":"prefix", "tape_sha256":digest(tape),"shots":len(ix),
            "width":c.num_qubits,"min_paid":min(r["paid"] for r in ix),"max_paid":max(r["paid"] for r in ix),
            "errors":{k:sum(r[k] for r in ix) for k in ("u","carrier","degree","scratch","phase")},
            "rows":ix}
    output(out,"prefix",result)
    print({k:v for k,v in result.items() if k!="rows"},flush=True)
    return all(v==0 for v in result["errors"].values())


def import_verifier(source):
    module = importlib.util.spec_from_file_location("official_for_raw_extract",source)
    official = importlib.util.module_from_spec(module)
    sys.modules[module.name] = official
    module.loader.exec_module(official)
    if version("kickmix") != "1.0.0":
        raise ValueError("KickMix 1.0.0 expected")
    return official


def full_batch(c,q,b,anc,sy,masks,gold,meas):
    sim=km.Simulator(batch_size=len(sy),seed=meas,counting_operations=True)
    sim.use_same_registers_as(c)
    s=bits(sy)
    m=bits(masks)
    sim.write_across_shots(q,s)
    sim.write_across_shots(b,m)
    sim.do(c)
    phases=sim.read_phase_flipped_across_shots()
    rq=sim.read_across_shots(q)!=s
    work=sim.read_across_shots(anc)
    rt=sim.read_across_shots(b)!=m
    union=np.any(rq,axis=0)|np.any(work,axis=0)|np.any(rt,axis=0)|(phases!=gold)
    return {"shots":len(sy),"restore":count(rq),"phase":int(np.count_nonzero(phases!=gold)),
            "scratch":count(work),"mask":count(rt),"union":int(np.count_nonzero(union)),
            "paid":sim.operation_statistics().num_toffoli_like}


def probe_full(tape,out,verifier,batches,canonical,salt_choice,skip_panel):
    official=import_verifier(verifier)
    sha=digest(tape)
    c=km.Circuit.from_file(tape,format="kmb")
    if canonical:
        same=tape.with_suffix(".canonical.kmb")
        try:
            c.to_file(same,format="kmb")
            if digest(same)!=sha:
                raise ValueError("stock KickMix canonical SHA differs")
        finally:
            same.unlink(missing_ok=True)
    spec=official.ProblemSpecDQI.benchmark_instance()
    syn,mask,anc=official.validate_registers(c,spec)
    q,b=km.array(syn),km.array(mask)
    table=official.FieldTables(km.GF2Field(spec.degree))
    wp=official.optimal_dqi_weights(spec.m,spec.max_errors,spec.degree,spec.r)**2

    # A separate legal panel probes every allowed weight and both zero-pivot and
    # singular examples. No truth enters the KMB or its gate generator.
    import random
    rng=random.Random(PANEL_SEED)
    samples=[]
    for weight in range(36):
        for mode in (0,1,6,7):
            x,e=ref.case(rng,weight,mode)
            s=ref.moments(x,e)
            m=[rng.randrange(4096) for _ in range(4095)]
            expected=ref.fold((m[ref.POINT_INDEX[pos]]&v).bit_count()&1 for pos,v in zip(x,e))
            samples.append((s,m,expected))
    rows=[]
    for start in range(0,len(samples) if not skip_panel else 0,64):
        group=samples[start:start+64]
        s,m,phi=map(np.array,zip(*group))
        rows.append({"start":start,**full_batch(c,q,b,anc,s,m,phi,941+start)})
    output(out,"full_all_weights",{"sha256":sha,"rows":rows})
    print("full all-weight", sum(r["union"] for r in rows), sum(r["shots"] for r in rows),flush=True)

    ok=not any(row["union"] for row in rows)
    summaries={}
    for salt,tag in SALTS:
        if salt_choice is not None and tag != salt_choice:
            continue
        start_time=time.monotonic()
        seed=official._initial_seed(sha,salt)
        pairs=np.random.SeedSequence(seed,pool_size=8).generate_state(8*400,dtype=np.uint64).reshape(-1,2,4)
        path=out/(tag+".jsonl")
        complete=[]
        # Keep exact input seeds and replay receipts for every completed batch.
        if path.exists():
            complete=[json.loads(line) for line in path.read_text().splitlines()]
            assert all(row["sha256"]==sha and row["salt"]==salt and row["batch"]==i
                       for i,row in enumerate(complete))
        with path.open("a",encoding="ascii",newline="\n") as stream:
            for i in range(len(complete),batches):
                sample,meas=[int.from_bytes(u.tobytes(),"little") for u in pairs[i]]
                sy,m,expected=official.sample_shots(spec, table,np.random.default_rng(sample),256,wp)
                row={"sha256":sha,"salt":salt,"sample_seed":sample,"measurement_seed":meas,
                     "batch":i,**full_batch(c,q,b,anc,sy,m,expected,meas)}
                complete.append(row)
                stream.write(json.dumps(row)+"\n")
                stream.flush()
                if i < 2 or i%8==7:
                    print(tag,i+1,row["union"],row["paid"],round(time.monotonic()-start_time,1),flush=True)
        totals={k:sum(r[k] for r in complete) for k in ("shots","restore","phase","scratch","mask","union","paid")}
        totals["mean_paid"]=totals["paid"]/totals["shots"] if totals["shots"] else None
        summaries[tag]=totals
        ok &= totals["union"]==0
        output(out,"own_sha",{"sha256":sha,"kickmix":version("kickmix"),"width":c.num_qubits,
                             "verifier_source_sha256":digest(verifier),"canonical_sha_checked":canonical,
                             "elapsed_seconds":round(time.monotonic()-start_time,2),"salts":summaries})
    return ok


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("prefix","full"))
    p.add_argument("tape",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--verifier",type=Path)
    p.add_argument("--batches",type=int,default=2)
    p.add_argument("--canonical",action="store_true")
    p.add_argument("--only-salt",choices=("default","notebook-verification"))
    p.add_argument("--skip-panel",action="store_true")
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    ok=probe_prefix(a.tape,a.out) if a.mode=="prefix" else probe_full(a.tape,a.out,a.verifier,a.batches,a.canonical,a.only_salt,a.skip_panel)
    if not ok:
        raise SystemExit(1)


if __name__=="__main__":
    main()
