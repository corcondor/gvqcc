from grow import *
words=words32() & np.uint64((1<<36)-1-(1<<20))
def contest(job):
    m,seed,trials,keep=job
    q=(json.load(open(f'runs/polish_{m}_1.json')) if m!=.02 else dict(h=start.tolist(),m=.02))
    a,b=masks(q['h'],m-.0018)
    p,n=words[a],words[b]
    res=grow(p,n,4,trials,keep,seed)
    for j,g in enumerate(res):
        blocks=[]
        for i in range(4):
            pos=p[g==i]
            ban=np.r_[n,p[g!=i]]
            block=shrink(plane(pos,ban),ban)
            blocks.append(block)
        size=list(map(len,blocks))
        print(m,j,size,flush=True)
        Path(f'runs/alt_{m}_{seed}_{j}.json').write_text(json.dumps(dict(blocks=blocks,source=q,groups=g.tolist(),forced=len(p),banned=len(n),grow_seed=seed)))
if __name__=='__main__':
    with Pool(6) as pool:pool.map(contest,[(m,i,1350,8) for i in (7,9) for m in (.02,.045,.019,.07,.006)])
