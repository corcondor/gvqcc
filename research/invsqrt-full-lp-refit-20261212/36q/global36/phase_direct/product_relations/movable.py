import pickle, kickmix as km
rows=str(km.Circuit.from_file('/home/claude/b1/data/parent.kmb')).splitlines()
hits=pickle.load(open('iv_hits.pkl','rb'))['hits']
for j,h in sorted(hits.items()):
    if h[0]!='lin_until': continue
    L=h[1]; a=rows[j].split(); t=int(a[3][1:]) if a[0]=='CCX' else None
    uses=[]
    for n in range(L+1,j):
        b=rows[n].split(); qs=[int(x[1:]) for x in b if x.startswith('q')]
        if t in qs:
            role='tgt' if (b[0] in('CX','CCX') and qs[-1]==t) or b[0]=='X' else ('phase' if b[0] in('Z','CZ','CCZ','Z_POW') else 'ctl/other')
            uses.append((n,role,rows[n]))
    bad=[u for u in uses if u[1]=='ctl/other']
    print(j,rows[j],'L',L,'span',j-L,'t-uses',len(uses),'blocking',len(bad), bad[:2])
