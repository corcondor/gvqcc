"""Native KickMix replay of every prescribed forward/reverse loader input.

This is a local native circuit check, not the official Chemistry metric.
"""
from pathlib import Path
import argparse, hashlib, importlib.metadata, json, time
import numpy as np
import kickmix as km
import reachable
from pin_inputs import pin


def main():
    ap=argparse.ArgumentParser();ap.add_argument('source',type=Path);ap.add_argument('receipt',type=Path)
    ap.add_argument('--seeds',type=int,nargs='+',default=[17,391,20261201]);args=ap.parse_args()
    pin(args.source)
    started=time.monotonic();w=np.load(args.source/'submission.npz')['angle_words'];N=len(w);assert N==1219
    qs=km.array([km.q(i) for i in range(128)]);records=[];totals=[]
    words=[np.zeros((35,N),bool)]+[((w[:,5*k:5*k+5,None]>>np.arange(7))&1).reshape(N,35).T.astype(bool) for k in range(15)]
    for seed in args.seeds:
        paid_total=0
        for k in range(15):
            p=args.source/f'angle_k_{k}.kmb';raw=reachable.read(p);c=km.Circuit.from_file(str(p))
            initial=np.zeros((128,2*N),bool);initial[:11]=np.tile(((np.arange(N)[None,:]>>np.arange(11)[:,None])&1).astype(bool),(1,2))
            initial[11:46]=np.concatenate([words[k],words[k+1]],axis=1)
            want=initial.copy();want[11:46]=np.concatenate([words[k+1],words[k]],axis=1)
            sim=km.Simulator(batch_size=2*N,seed=seed,counting_operations=True);sim.use_same_registers_as(c)
            sim.write_across_shots(qs,initial);sim.do(c)
            actual=sim.read_across_shots(qs);phase=sim.read_phase_flipped_across_shots()
            value_errors=int(np.any(actual!=want,axis=0).sum());phase_errors=int(phase.sum())
            assert value_errors==phase_errors==0,(seed,k,value_errors,phase_errors)
            paid=int(sim.operation_statistics().num_toffoli_like);paid_total+=paid
            counts={str(op):sum(g[0]==op for g in raw['gates']) for op in (49,176)}
            assert paid==counts['49']*2*N and counts['176']==0
            records.append(dict(seed=seed,bank=k,shots=2*N,value_errors=value_errors,phase_errors=phase_errors,paid_total=paid,sha256=hashlib.sha256(raw['raw']).hexdigest(),instructions=len(raw['gates']),qubits=raw['Q']))
        assert paid_total==3262*2*N
        totals.append(dict(seed=seed,loader_executions=30*N,paid_total=paid_total,paid_per_complete_pass=paid_total/(2*N)))
        print(json.dumps(totals[-1]),flush=True)
    result=dict(status='PASS',kickmix_version=importlib.metadata.version('kickmix'),source_npz_sha256=hashlib.sha256((args.source/'submission.npz').read_bytes()).hexdigest(),addresses=N,directions=2,seeds=args.seeds,loader_executions=30*N*len(args.seeds),value_errors=0,phase_errors=0,qubits=128,instructions=sum(r['instructions'] for r in records[:15]),totals=totals,banks=records,seconds=time.monotonic()-started,official_chemistry_metric=False,new_paid_reduction=0)
    args.receipt.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')


if __name__=='__main__':main()
