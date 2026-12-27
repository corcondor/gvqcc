"""Screen two simultaneous control shifts with exact off-group product preservation."""
import argparse, json, sys
from pathlib import Path
import numpy as np

def canonical(columns):
    piv={}
    for v,tag in columns:
        while v:
            row=piv.get(v.bit_length()-1)
            if row is None:
                piv[v.bit_length()-1]=v,tag
                break
            v^=row[0];tag^=row[1]
    return list(piv.values())

def shortened(columns, mask):
    piv={}; kernel=[]
    for v,tag in columns:
        rem=v&mask
        while rem:
            h=rem.bit_length()-1
            a=piv.get(h)
            if a is None:
                piv[h]=(rem,v,tag);break
            rem^=a[0];v^=a[1];tag^=a[2]
        else:
            if v:kernel.append((v,tag))
    return kernel

def subsets(columns):
    out=[(0,0)]
    for v,c in columns:
        out += [(a^v,b^c) for a,b in out]
    return out

def main():
    cli=argparse.ArgumentParser();cli.add_argument('--family',type=Path,required=True);cli.add_argument('--verifier',type=Path,required=True);cli.add_argument('--out',type=Path,required=True);cli.add_argument('--limit',type=int,default=12);cli.add_argument('--banks',type=int,nargs='+',default=[14]);args=cli.parse_args()
    sys.path.insert(0,str(args.verifier))
    from verify_native_extended import parse, targets, initial
    aw=np.load(args.family/'submission.npz')['angle_words'];tt=targets(aw);n=len(aw);msk=(1<<n)-1
    records=[];stats=[]
    for k in args.banks:
        c=parse(args.family/f'angle_k_{k}.kmb');s=initial(c,tt[k],n);t=initial(c,tt[k+1],n)
        stat=dict(bank=k,sites=0,group_sites=0,limited=0,max_kernel=0,two_control_pairs=0)
        for i,(raw,q,m,cc) in enumerate(c['ops']):
            if raw==49 and 11<=q[-1]<46:
                a,b,target=q
                pa,pb=s[a],s[b]
                if (pa,pb)==(t[a],t[b]):
                    # Avoid writing either source and restrict to word-independent sources.
                    sources=canonical([(msk,1<<128)]+[(s[j],1<<j) for j in range(128) if j not in q and s[j]==t[j] and (j<11 or j>=46)])
                    stat['sites']+=1
                    for g in range(9):
                        within=((1<<127)-1)<<(76+127*g);outside=msk^within
                        full=shortened(sources,pa&pb&outside)
                        stat['max_kernel']=max(stat['max_kernel'],len(full))
                        if not full:continue
                        stat['group_sites']+=1
                        if len(full)>args.limit:stat['limited']+=1
                        for da,ca in subsets(full[:args.limit])[1:]:
                            q1=pa^da
                            # Find db with q1*(pb+db)=pa*pb outside the chosen fiber.
                            goal=(da&pb)&outside
                            piv={};ks=[]
                            for v,tag in full:
                                r=(v&q1)&outside
                                while r:
                                    h=r.bit_length()-1
                                    e=piv.get(h)
                                    if e is None:piv[h]=(r,v,tag);break
                                    r^=e[0];v^=e[1];tag^=e[2]
                                else:ks.append((v,tag))
                            db=cb=0
                            while goal:
                                e=piv.get(goal.bit_length()-1)
                                if e is None:break
                                goal^=e[0];db^=e[1];cb^=e[2]
                            if goal:continue
                            for u,tag in [(0,0)]+ks:
                                vb=db^u; tb=cb^tag
                                if not vb:continue
                                diff=(q1&(pb^vb))^(pa&pb)
                                if not diff:continue
                                assert not(diff&outside)
                                stat['two_control_pairs']+=1
                                if len(records)<5000:records.append(dict(bank=k,index=i,wires=list(q),group=g,da=ca,db=tb,rows=[j for j in range(76+127*g,76+127*(g+1)) if diff>>j&1]))
            for state in (s,t):
                if raw==17:state[q[0]]^=msk
                elif raw==33:state[q[1]]^=state[q[0]]
                elif raw==34:state[q[0]],state[q[1]]=state[q[1]],state[q[0]]
                elif raw==49:state[q[2]]^=state[q[0]]&state[q[1]]
                elif raw==80:state[q[0]]=0
        stats.append(stat)
        args.out.write_text(json.dumps(dict(stats=stats,records=records),indent=2));print(stat,flush=True)
if __name__=='__main__':main()
