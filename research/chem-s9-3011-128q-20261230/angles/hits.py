from one import *
data=np.load('cart.npz'); M=data['M']; v=data['v']
L=data['L']; c=data['c']; b=data['b']
t,T=np.linalg.eigh(M)
base_g=np.sum(abs(t))-np.sum(t)
baseline=json.loads((Path(__file__).resolve().parents[1]/'records'/'S9R_default.json').read_text())
g0=baseline['metrics']['E_gap']
lam0=baseline['metrics']['Lambda']
def classify(wins):
    out=[]
    for row,j,k,e2,e1,dt in wins:
        z=W[row:row+1].copy();z[:,j]^=1<<k
        y=reconstruct_u_vectors(z/64,E)[0];y/=np.linalg.norm(y)
        d=np.outer(y,y)-np.outer(v[row],v[row])
        eps=np.linalg.eigvalsh(M-c[row-76]*d)
        g=g0+dt-base_g;lam=lam0+abs(eps).sum()-abs(t).sum()
        gain=np.sqrt(g0*(2*lam0-g0))-np.sqrt(g*(2*lam-g))
        out.append(dict(row=row,edge=j,bit=k,e1=e1,e2=e2,gap=float(g),gain_lambda_eff=float(gain),gap_ok=bool(g>3.914898)))
    return sorted(out,key=lambda p:-p['gain_lambda_eff'])
if __name__=='__main__':
    alt=classify([p for p in json.loads(Path('two.json').read_text())if p[4]<.02])
    Path('hits.json').write_text(json.dumps(alt,indent=2))
    ok=[p for p in alt if p['gap_ok']]
    print('gapcheck',len(ok),sum(p['gain_lambda_eff']>0 for p in ok))
    print(ok[:6])
    print('tag',[(x['row'],x['edge'],x['bit'])for x in ok if x['bit']>=5])
