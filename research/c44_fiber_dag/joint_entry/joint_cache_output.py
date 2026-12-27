"""Emit physically coupled pairs comprising a scratch rewrite plus a second paid-site rewrite."""
import argparse,json
from collections import defaultdict
from pathlib import Path

def main():
    p=argparse.ArgumentParser();p.add_argument('cache',type=Path);p.add_argument('output',type=Path);p.add_argument('terminal',type=Path,nargs='+');p.add_argument('--max',type=int,default=3);a=p.parse_args()
    seeds=[];contacts=defaultdict(list);seen=set();span={}
    for kind,path in [('cache',a.cache)]+[('terminal',q)for q in a.terminal]:
        for r in json.loads(path.read_text()):
            if len(r['rows'])>a.max:continue
            key=(r['bank'],r['index'],r['da'],r['db'],r.get('aff',0))
            if key in seen:continue
            seen.add(key);r={k:r[k] for k in ('bank','index','wires','rows','group','da','db','aff','id')};r['kind']=kind
            seeds.append(r)
            for j in r['rows']:contacts[j].append(len(seeds)-1)
    recs=[];count=defaultdict(int)
    for i,s in enumerate(seeds):
        if s['kind']!='cache':continue
        js=set(j for x in s['rows']for j in contacts[x] if j>i)
        for j in js:
            t=seeds[j];rows=sorted(set(s['rows'])|set(t['rows']))
            if len(rows)>a.max or s['group']!=t['group'] or (s['bank'],s['index'])==(t['bank'],t['index']):continue
            recs.append(dict(bank=min(s['bank'],t['bank']),group=s['group'],rows=rows,patches=[s,t]))
            count[t['kind']]+=1
    print('pair counts',dict(count),len(recs),flush=True)
    a.output.write_text(json.dumps(dict(records=recs),separators=(',',':')))
if __name__=='__main__':main()
