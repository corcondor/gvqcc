"""Compare the changed 5-word batches and changed input/output transitions."""
import sys,json
from pathlib import Path
import numpy as np

def summarize(source,result):
    original=np.load(source)['angle_words']
    base=original.reshape(-1,15,5)
    def stream(batch):
        prior=np.zeros_like(batch)
        prior[:,1:,:]=batch[:,:-1,:]
        return batch^prior
    records=[]
    for item in result['passing_moves']:
        words=original.copy()
        changes=result['changes']+[result['first'],item['change']]
        for addr,col,step in changes:
            words[addr,col]=(words[addr,col]+step)%128
        new=words.reshape(-1,15,5)
        batch=np.flatnonzero(np.any(base!=new,axis=(0,2))).tolist()
        transitions=np.flatnonzero(np.any(stream(base)!=stream(new),axis=(0,2))).tolist()
        records.append(dict(changes=changes,addresses=len({m[0] for m in changes}),
                       batches=batch,affected_banks=transitions,count=len(transitions),e1=item['e1']))
    records.sort(key=lambda r:(r['count'],r['e1']))
    minimum=records[0]['count']
    return dict(minimum=minimum,minimum_count=sum(r['count']==minimum for r in records),records=records)

if __name__=='__main__':
    print(json.dumps(summarize(sys.argv[1],json.loads(Path(sys.argv[2]).read_text())),indent=2,allow_nan=False))

