// nl3: finer cost (mismatch bits + garbage residual bits) and variable length with penalty.
// args: iters seed T0 del(-1 none) garbageidx Ltarget Lmax lambda ; env RS
#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64;
int n,N,NW,nind,ne; int GM=0; vector<vector<u64>> A,T,E; vector<int> Lf,kf; mt19937_64 rng;
struct Op{int u,a,ca,b,cb;};
vector<vector<u64>> basis; vector<int> piv;
void addv(vector<u64> v){ for(size_t i=0;i<basis.size();i++) if(v[piv[i]>>6]>>(piv[i]&63)&1) for(int w=0;w<NW;w++) v[w]^=basis[i][w];
  for(int w=0;w<NW;w++) if(v[w]){int p=w*64+__builtin_ctzll(v[w]); for(size_t i=0;i<basis.size();i++) if(basis[i][p>>6]>>(p&63)&1) for(int x=0;x<NW;x++) basis[i][x]^=v[x]; basis.push_back(v); piv.push_back(p); return;} }
int resid(vector<u64> v){ for(size_t i=0;i<basis.size();i++) if(v[piv[i]>>6]>>(piv[i]&63)&1) for(int w=0;w<NW;w++) v[w]^=basis[i][w]; int c=0; for(int w=0;w<NW;w++) c+=__builtin_popcountll(v[w]); return c;}
int GW=0;
bool legal1(const Op&x){ if(!x.u||(x.u&~GW)) return false; if(__builtin_parity(x.a&x.u)||__builtin_parity(x.b&x.u)) return false; if(!x.a&&!x.ca) return false; if(!x.b&&!x.cb) return false; return true;}
long evalc(const vector<Op>&o,const vector<int>&G,int*bits=0){
  static u64 s[32][64],t[32][64]; for(int i=0;i<n;i++){ for(int w=0;w<NW;w++){u64 v=0; for(int j=0;j<n;j++) if(G[i]>>j&1) v^=A[j][w]; s[i][w]=v;} }
  for(auto&x:o){ u64 f[64]; for(int w=0;w<NW;w++){u64 p=x.ca?~0ULL:0,q=x.cb?~0ULL:0; for(int j=0;j<n;j++){ if(x.a>>j&1)p^=s[j][w]; if(x.b>>j&1)q^=s[j][w];} f[w]=p&q;}
    for(int j=0;j<n;j++) if(x.u>>j&1) for(int w=0;w<NW;w++) s[j][w]^=f[w]; }
  long c=0; for(int i=nind;i<n;i++){ for(int w=0;w<NW;w++){u64 v=kf[i]?~0ULL:0; for(int j=0;j<n;j++) if(Lf[i]>>j&1) v^=s[j][w]; t[i][w]=v;}
    if(GM>>i&1){ vector<u64> g(t[i],t[i]+NW); c+=resid(g); continue;} for(int w=0;w<NW;w++) c+=__builtin_popcountll(t[i][w]^T[i][w]); }
  if(bits)*bits=c; return c;}
Op randop(){ Op x; do{ x.u=0; int p=nind+rng()%(n-nind), q=nind+rng()%(n-nind); x.u=(1<<p)|(1<<q); if(p==q) x.u=1<<p; x.a=rng()&((1<<n)-1); x.b=rng()&((1<<n)-1); if(rng()&1) x.a&=(1<<nind)-1; x.ca=rng()&1; x.cb=rng()&1; if(__builtin_parity(x.a&x.u)) x.a^=x.u&-x.u; if(__builtin_parity(x.b&x.u)) x.b^=x.u&-x.u;}while(!legal1(x)); return x;}
int main(int argc,char**argv){ long iters=atol(argv[1]); rng.seed(atoi(argv[2])); double T0=atof(argv[3]); int del=atoi(argv[4]); {char*q=strdup(argv[5]); for(char*t=strtok(q,",");t;t=strtok(0,",")) GM|=1<<atoi(t);}
  int Lt=atoi(argv[6]), Lmax=atoi(argv[7]); double lam=atof(argv[8]);
  cin>>n>>N>>nind; NW=N/64; vector<int> Wr(n); for(auto&x:Wr)cin>>x;
  auto rd=[&](vector<vector<u64>>&M,int m){M.assign(m,vector<u64>(NW)); for(int i=0;i<m;i++)for(int w=0;w<NW;w++){string h;cin>>h;M[i][w]=stoull(h,0,16);}};
  rd(A,n); rd(T,n); cin>>ne; rd(E,ne); int no; cin>>no; vector<Op> o(no); for(auto&x:o)cin>>x.u>>x.a>>x.ca>>x.b>>x.cb; Lf.resize(n);kf.resize(n); for(auto&x:Lf)cin>>x; for(auto&x:kf)cin>>x;
  for(int i=nind;i<n;i++) GW|=1<<i;
  { vector<u64> one(NW,~0ULL); addv(one); for(int i=0;i<ne;i++) addv(E[i]); for(int i=0;i<ne;i++) for(int j=i+1;j<ne;j++){ vector<u64> v(NW); for(int w=0;w<NW;w++) v[w]=E[i][w]&E[j][w]; addv(v);} }
  vector<int> G(n); for(int i=0;i<n;i++) G[i]=1<<i; fprintf(stderr,"loaded L=%d cost=%ld\n",no,evalc(o,G));
  if(del>=0) o.erase(o.begin()+del);
  auto score=[&](long c,int L){ return c + lam*max(0,L-Lt)*64; };
  long c=evalc(o,G); double sc=score(c,o.size()); long bestc=LONG_MAX; vector<Op> bo=o; vector<int> bG=G; double bsc=sc; long RS=getenv("RS")?atol(getenv("RS")):500000;
  if((int)o.size()<=Lt) bestc=c;
  fprintf(stderr,"start L=%zu cost %ld\n",o.size(),c);
  for(long it=0;it<iters;it++){ auto nO=o; auto g=G; int L=nO.size(); int r=rng()%11; int k=rng()%L; Op&x=nO[k];
    if(r==0) x.u^=1<<(nind+rng()%(n-nind)); else if(r==1) x.a^=1<<(rng()%n); else if(r==2) x.b^=1<<(rng()%n);
    else if(r==3){ if(rng()&1) x.ca^=1; else x.cb^=1; }
    else if(r==4){ int i=nind+rng()%(n-nind), j=rng()%n; if(i==j) continue; g[i]^=g[j]; }
    else if(r==5){ int j=rng()%L; swap(nO[k],nO[j]); }
    else if(r==6){ int p=rng()%(n-nind)+nind, q=rng()%(n-nind)+nind; if(p==q) continue; x.u=(1<<p)|(1<<q); x.b=x.u; x.cb=0; x.a=rng()&((1<<nind)-1); x.ca=rng()&1; }
    else if(r==7){ int j=rng()%L; if(rng()&1) x.a=nO[j].b; else x.b=nO[j].a; }
    else if(r==8){ if(L>=Lmax) continue; nO.insert(nO.begin()+rng()%(L+1), randop()); }
    else if(r==9){ if(L<=1) continue; nO.erase(nO.begin()+k); }
    else { int t=nind+rng()%(n-nind); int bit=1<<t; if(rng()&1){ if(!(x.a&~((1<<nind)-1))) continue; x.a^=bit;} else x.b^=bit; }
    bool ok=true; for(auto&y:nO) if(!legal1(y)){ok=false;break;} if(!ok) continue;
    long nc=evalc(nO,g); double nsc=score(nc,nO.size()); double Tm=T0*(1-(double)(it%RS)/RS)+0.5;
    if(nsc<=sc || exp((sc-nsc)/Tm)>(rng()%1000000)/1e6){o=nO;G=g;c=nc;sc=nsc;}
    if(sc<bsc){bsc=sc;bo=o;bG=G;}
    if((int)o.size()<=Lt && c<bestc){ bestc=c; fprintf(stderr,"it %ld L=%zu bestbits %ld\n",it,o.size(),bestc);
      if(c==0){ for(int i=0;i<n;i++)printf("%d ",G[i]); printf("\n"); for(auto&y:o)printf("%d %d %d %d %d\n",y.u,y.a,y.ca,y.b,y.cb); fflush(stdout); return 0;} }
    if(it%RS==RS-1){o=bo;G=bG;c=evalc(o,G);sc=bsc;}
  } fprintf(stderr,"final bestbits %ld\n",bestc);}
