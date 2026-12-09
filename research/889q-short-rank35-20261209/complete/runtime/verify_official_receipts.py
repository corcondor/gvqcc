"""Construct official inputs independently, then audit all or any completed own-hash 256-shot batches."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import sqlite3
import zlib
import numpy as np
import kickmix as km
import verify_submission_dqi as v
PIN='f14274bc0943fb9769ddb01131be6063191a15009fe1caf1d4bdd9fd25194e65'

def inputs(sha):
    if hashlib.sha256(Path(v.__file__).read_bytes()).hexdigest()!=PIN:raise ValueError('wrong verifier')
    spec=v.ProblemSpecDQI.benchmark_instance()
    table=v.FieldTables(km.GF2Field(12))
    pr=v.optimal_dqi_weights(spec.m,spec.max_errors,spec.degree,spec.r)**2
    by_salt={}
    for label,salt in [('default',''),('notebook','notebook-verification')]:
        seq=np.random.SeedSequence(v._initial_seed(sha,salt),pool_size=8)
        source=seq.generate_state(3200,np.uint64).reshape(400,2,4)
        result=[]
        for i,words in enumerate(source):
            dat,coin=(int.from_bytes(w,'little') for w in words)
            wt=np.random.default_rng(dat).choice(36,256,p=pr).astype(np.uint8)
            h=hashlib.sha256()
            for arr in v.sample_shots(spec,table,np.random.default_rng(dat),256,pr):
                h.update(memoryview(np.ascontiguousarray(arr)).cast('B'))
            result.append(dict(task=[256*i,dat,coin],input=h.hexdigest(),weight=hashlib.sha256(wt.tobytes()).hexdigest()))
        by_salt[label]=result
    return dict(sha256=sha,pinned_verifier=PIN,salts=by_salt)

def audit(directory,expected,partial=False):
    ident=json.loads((directory/'identity.json').read_text())
    if ident['sha256']!=expected['sha256'] or ident['official_sha256']!=expected['pinned_verifier']:raise ValueError('wrong identity')
    out={}
    with sqlite3.connect((directory/'batches.sqlite').resolve().as_uri()+'?mode=ro',uri=True) as db:
        db.execute('begin')
        for label,cases in expected['salts'].items():
            total=Counter()
            ranks={str(i):Counter() for i in range(36)}
            tiers={}
            used=[]
            for ix,blob in db.execute('select idx,data from batches where tag=? order by idx',(label,)):
                r=json.loads(zlib.decompress(blob));target=cases[ix//256]
                if ix%256 or r['task']!=target['task'] or r['input_phase_sha256']!=target['input'] or hashlib.sha256(bytes(r['weights'])).hexdigest()!=target['weight']:
                    raise ValueError('source, input hash, weight or measurement coin differs')
                if len(r['paid'])!=256 or len(r['weights'])!=256:raise ValueError('invalid lane count')
                flags={k:set(vv) for k,vv in r['errors'].items()}
                if flags['syndrome']|flags['workspace']!=flags['value'] or flags['raw_phase']-flags['value']!=flags['scored_phase']:
                    raise ValueError('per-lane flags inconsistent')
                if any(len(s)!=len(r['errors'][k]) or any(i<0 or i>=256 for i in s) for k,s in flags.items()):
                    raise ValueError('duplicate or invalid lane')
                val,phase,paid,ops=r['upstream_result']
                if (val,phase,paid)!=(len(flags['value']),len(flags['scored_phase']),sum(r['paid'])) or paid!=sum(ops.get(k,0) for k in ('CCX','CCZ','CSWAP')):
                    raise ValueError('scored result or paid inconsistency')
                total.update(shots=256,paid=paid)
                total.update({k:len(s) for k,s in flags.items()})
                for i,w in enumerate(r['weights']):
                    # These are observation bands, independent of a circuit's route names.
                    cost=r['paid'][i]
                    tier='under_10k' if cost<10000 else ('10k_to_330k' if cost<330000 else 'at_least_330k')
                    for g in (ranks[str(w)],tiers.setdefault(tier,Counter())):
                        g.update(shots=1,paid=cost)
                        g.update({k:int(i in s) for k,s in flags.items()})
                used.append(ix)
            complete=used==list(range(0,102400,256))
            if not partial and not complete:raise ValueError('incomplete '+label)
            if total['shots']:
                total['mean_paid']=total['paid']/total['shots']
            summary={'complete':complete,'batches':len(used),'counts':total,'by_weight':ranks,'by_cost':tiers}
            if complete:
                upper=v.clopper_pearson_upper_bound(total['value']+total['scored_phase'],102400,log2_delta=-128)
                expected_status='PASS' if upper < 1/16 else 'FAIL'
                report=json.loads((directory/f'official-{label}.json').read_text())
                if report['status']!=expected_status:raise ValueError('upper bound or upstream verdict mismatch')
                if expected_status=='FAIL':
                    for token in [f"value_errors={total['value']}/102400",f"phase_errors={total['scored_phase']}/102400",f"{upper:.4f}"]:
                        if token not in report['error']:raise ValueError('reference error message mismatch')
                summary.update(confidence_upper=upper,official_result=report)
            out[label]=summary
    return dict(identity=ident,salts=out)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest='cmd',required=True)
    g=sub.add_parser('inputs');g.add_argument('sha');g.add_argument('destination',type=Path)
    c=sub.add_parser('audit');c.add_argument('directory',type=Path);c.add_argument('inputs',type=Path);c.add_argument('destination',type=Path);c.add_argument('--partial',action='store_true')
    args=p.parse_args()
    result=inputs(args.sha) if args.cmd=='inputs' else audit(args.directory,json.loads(args.inputs.read_text()),args.partial)
    args.destination.write_text(json.dumps(result,indent=2)+'\n')
