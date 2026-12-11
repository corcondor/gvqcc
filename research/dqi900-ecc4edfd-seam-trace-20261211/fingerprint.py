"""Diagnostic bit histories, not a production circuit. stdlib only."""
import argparse
import json
import random

def mul(a,b):
    z=0
    while b:
        if b&1: z^=a
        b>>=1
        a<<=1
        if a&4096: a^=0x1053
    return z

def columns(words):
    return [sum(((w>>b)&1)<<i for i,w in enumerate(words)) for b in range(12)]

def basis(cols, mask):
    piv={}
    for j,x in enumerate(cols):
        fit=x&mask
        while fit:
            p=fit.bit_length()-1
            if p not in piv:
                piv[p]=(fit,x)
                break
            f,y=piv[p]
            fit^=f
            x^=y
    return piv

def matches(x,piv,mask):
    fit=x&mask
    while fit:
        p=fit.bit_length()-1
        if p not in piv: return False
        f,y=piv[p]
        fit^=f
        x^=y
    return x==0

def scan(expected, states, fit_count, gauge_wires=(), gauge_values=()):
    """Rows must already be independent shots on the same guard version.
    expected: shots x words (canonical 12-bit coefficients);
    states: shots x physical wires (bits); gauge_wires: 12 presumed wires of g
    in any fixed basis, already discovered/identified separately.
    """
    assert len(expected)==len(states)>fit_count>0
    assert all(len(r)==len(expected[0]) and all(0<=x<4096 for x in r) for r in expected)
    assert all(len(r)==len(states[0]) and all(x in (0,1) for x in r) for r in states)
    mask=(1<<fit_count)-1
    traces=[sum(x<<i for i,x in enumerate(w)) for w in zip(*states)]
    assert not (gauge_values and gauge_wires)
    ag=[traces[q] for q in gauge_wires]
    if ag and (len(ag)!=12 or len(basis(ag,mask))!=12):
        raise ValueError('gauge bank does not have full rank')
    if len(ag)*12>=fit_count:
        raise ValueError('lifted feature space needs more fitting rows')
    if gauge_values:
        assert len(gauge_values)==len(expected) and all(0<x<4096 for x in gauge_values)
        expected=[[mul(g,w) for w in row] for g,row in zip(gauge_values,expected)]
    rows=[]
    for xs in zip(*expected):
        c=columns(xs)
        features=[x&g for x in c for g in ag] if ag else c
        piv=basis(features,mask)
        if len(piv)!=len(basis(features,(1<<len(states))-1)):
            rows.append({'fit_rank':len(piv),'wires':[],'rank_changed':True})
            continue
        hit=[q for q,x in enumerate(traces) if q not in gauge_wires and x not in (0,(1<<len(states))-1) and matches(x,piv,mask)]
        rows.append({'fit_rank':len(piv),'wires':hit,'wire_rank':len(basis([traces[q] for q in hit],mask))})
    counts={}
    for row in rows:
        for q in row['wires']: counts[q]=counts.get(q,0)+1
    for row in rows:
        row['candidate_only'] = bool(ag)
        row['unique_full_word']=(len(row['wires'])==row.get('wire_rank')==12 and all(counts[q]==1 for q in row['wires']))
    return rows

def exact_words(labels, amplitudes):
    p=[1]
    for a in labels:
        nxt=[0]*(len(p)+1)
        for j,x in enumerate(p):
            nxt[j]^=mul(a,x)
            nxt[j+1]^=x
        p=nxt
    s=[0]*35
    for a,e in zip(labels,amplitudes):
        for j in range(35):
            e=mul(e,a)
            s[j]^=e
    n=[0]*35
    for j in range(35):
        for k in range(35-j): n[j]^=mul(s[k],p[j+k+1])
    return p[:-1]+n

def fixture():
    rng=random.Random(0xEFF4EDFD)
    count=256
    bank=[list(range(12)) for _ in range(71)]
    for i in range(71):
        bank[i]=[1<<j for j in bank[i]]
        for _ in range(100):
            a,b=rng.sample(range(12),2)
            bank[i][a]^=bank[i][b]
    q=list(range(900))
    rng.shuffle(q)
    expected=[]
    obs=[]
    gauge=[]
    for _ in range(count):
        vals=exact_words(rng.sample(range(1,4096),35),[rng.randrange(1,4096) for _ in range(35)])
        expected.append(vals)
        g=rng.randrange(1,4096)
        gauge.append(g)
        ws=[mul(g,w) for w in vals]+[g]
        wire=[(x&b).bit_count()&1 for x,bs in zip(ws,bank) for b in bs]+[rng.randrange(2) for _ in range(48)]
        obs.append([wire[j] for j in q])
    gw=[q.index(j) for j in range(840,852)]
    targets=[set(q.index(12*w+j) for j in range(12)) for w in range(70)]
    result={}
    for key,args in [('ignore_gauge',{}),('exact_gauge',{'gauge_values':gauge}),('anchor_any_basis',{'gauge_wires':gw}),('wrong_anchor',{'gauge_wires':[q.index(j) for j in range(852,864)]})]:
        rows=scan(expected,obs,192,**args)
        stats={'hits':sum(len(t&set(r['wires'])) for r,t in zip(rows,targets)),
               'false_memberships':sum(len(set(r['wires'])-t) for r,t in zip(rows,targets)),
               'unique_full_words':sum(r['unique_full_word'] for r in rows)}
        result[key]=stats
    assert [result[k]['hits'] for k in result]==[0,840,840,0],result
    assert all(r['false_memberships']==0 for r in result.values()),result
    return result

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',nargs='?',help='JSON: expected, states, fit_count, optional gauge_wires or gauge_values; not authentication')
    args=ap.parse_args()
    print(json.dumps(scan(**json.load(open(args.input))) if args.input else fixture(),indent=2))
