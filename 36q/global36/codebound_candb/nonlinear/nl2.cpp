// nonlinear search: ops s ^= U * (a.s+ca)(b.s+cb); start s=G*A; out r=Lf*s+kf; data exact, garbage quadratic in E
// args: iters seed T0 del(-1 none) garbageidx ; env RS reset period, LADD extra random ops
#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64;
int n,N,NW,nind,ne,gidx; int GM=0; vector<vector<u64>> A,T,E; vector<int> Lf,kf; mt19937_64 rng;
struct Op{int u,a,ca,b,cb;};
vector<vector<u64>> basis; vector<int> piv; // echelon basis of quadratic space
void addv(vector<u64> v){ for(size_t i=0;i<basis.size();i++) if(v[piv[i]>>6]>>(piv[i]&63)&1) for(int w=0;w<NW;w++) v[w]^=basis[i][w];
  for(int w=0;w<NW;w++) if(v[w]){int p=w*64+__builtin_ctzll(v[w]); for(size_t i=0;i<basis.size();i++) if(basis[i][p>>6]>>(p&63)&1) for(int x=0;x<NW;x++) basis[i][x]^=v[x]; basis.push_back(v); piv.push_back(p); return;} }
bool inspan(vector<u64> v){ for(size_t i=0;i<basis.size();i++) if(v[piv[i]>>6]>>(piv[i]&63)&1) for(int w=0;w<NW;w++) v[w]^=basis[i][w]; for(int w=0;w<NW;w++) if(v[w]) return false; return true;}
int GW=0; // group coord mask
bool legal(const vector<Op>&o){ for(auto&x:o){ if(!x.u||(x.u&~GW)) return false; if(__builtin_parity(x.a&x.u)||__builtin_parity(x.b&x.u)) return false; if(!x.a&&!x.ca) return false; if(!x.b&&!x.cb) return false;} return true;}
int evalc(const vector<Op>&o,const vector<int>&G,bool full,int*gbad=0){
  static u64 s[32][64],t[32][64]; for(int i=0;i<n;i++){ for(int w=0;w<NW;w++){u64 v=0; for(int j=0;j<n;j++) if(G[i]>>j&1) v^=A[j][w]; s[i][w]=v;} }
  for(auto&x:o){ u64 f[64]; for(int w=0;w<NW;w++){u64 p=x.ca?~0ULL:0,q=x.cb?~0ULL:0; for(int j=0;j<n;j++){ if(x.a>>j&1)p^=s[j][w]; if(x.b>>j&1)q^=s[j][w];} f[w]=p&q;}
    for(int j=0;j<n;j++) if(x.u>>j&1) for(int w=0;w<NW;w++) s[j][w]^=f[w]; }
  int c=0; static bool DUMP=false; if(full&&getenv("DUMPX")) DUMP=true; for(int i=nind;i<n;i++){ for(int w=0;w<NW;w++){u64 v=kf[i]?~0ULL:0; for(int j=0;j<n;j++) if(Lf[i]>>j&1) v^=s[j][w]; t[i][w]=v;}
    if(GM>>i&1) continue; int pc=0; for(int w=0;w<NW;w++) pc+=__builtin_popcountll(t[i][w]^T[i][w]); if(pc) c+=1+pc/64; if(DUMP&&pc){ fprintf(stderr,"  wire idx %d mismatch %d/%d at",i,pc,N); for(int w=0;w<NW;w++){u64 d=t[i][w]^T[i][w]; while(d){int b=__builtin_ctzll(d); d&=d-1; fprintf(stderr," %d",w*64+b);}} fprintf(stderr,"\n");} }
  if(c==0||full){ bool ok=true; for(int i=nind;i<n;i++) if(GM>>i&1){ vector<u64> g(t[i],t[i]+NW); if(!inspan(g)){ok=false; c+=4;} } if(gbad)*gbad=!ok; }
  return c;}
int main(int argc,char**argv){ long iters=atol(argv[1]); rng.seed(atoi(argv[2])); double T0=atof(argv[3]); int del=atoi(argv[4]); {char*q=strdup(argv[5]); for(char*t=strtok(q,",");t;t=strtok(0,",")) GM|=1<<atoi(t);}
  cin>>n>>N>>nind; NW=N/64; vector<int> Wr(n); for(auto&x:Wr)cin>>x;
  auto rd=[&](vector<vector<u64>>&M,int m){M.assign(m,vector<u64>(NW)); for(int i=0;i<m;i++)for(int w=0;w<NW;w++){string h;cin>>h;M[i][w]=stoull(h,0,16);}};
  rd(A,n); rd(T,n); cin>>ne; rd(E,ne); int no; cin>>no; vector<Op> o(no); for(auto&x:o)cin>>x.u>>x.a>>x.ca>>x.b>>x.cb; Lf.resize(n);kf.resize(n); for(auto&x:Lf)cin>>x; for(auto&x:kf)cin>>x;
  for(int i=nind;i<n;i++) GW|=1<<i;
  // quadratic basis over E
  { vector<u64> one(NW,~0ULL); addv(one); for(int i=0;i<ne;i++) addv(E[i]); for(int i=0;i<ne;i++) for(int j=i+1;j<ne;j++){ vector<u64> v(NW); for(int w=0;w<NW;w++) v[w]=E[i][w]&E[j][w]; addv(v);} }
  fprintf(stderr,"quad basis dim %zu of N=%d\n",basis.size(),N);
  vector<int> G(n); for(int i=0;i<n;i++) G[i]=1<<i; int gb; int c0=evalc(o,G,true,&gb); fprintf(stderr,"loaded L=%d legal=%d cost=%d garbage_bad=%d\n",no,legal(o),c0,gb);
  if(del>=0){ o.erase(o.begin()+del); }
  int L=o.size(); int c=evalc(o,G,false),best=c; auto bo=o; auto bG=G; long RS=getenv("RS")?atol(getenv("RS")):200000;
  fprintf(stderr,"start L=%d cost %d\n",L,c);
  for(long it=0;it<iters;it++){ auto nO=o; auto g=G; int r=rng()%8; int k=rng()%L; Op&x=nO[k];
    if(r==0) x.u^=1<<(nind+rng()%(n-nind)); else if(r==1) x.a^=1<<(rng()%n); else if(r==2) x.b^=1<<(rng()%n);
    else if(r==3){ if(rng()&1) x.ca^=1; else x.cb^=1; }
    else if(r==4){ int i=nind+rng()%(n-nind), j=rng()%n; if(i==j) continue; g[i]^=g[j]; }
    else if(r==5){ int j=rng()%L; swap(nO[k],nO[j]); }
    else if(r==6){ // random CSWAP-like: pattern form x pair
      int p=rng()%(n-nind)+nind, q=rng()%(n-nind)+nind; if(p==q) continue; x.u=(1<<p)|(1<<q); x.b=x.u; x.cb=0; x.a=rng()&((1<<nind)-1); x.ca=rng()&1; }
    else { int j=rng()%L; if(rng()&1) x.a=nO[j].b; else x.b=nO[j].a; }
    if(!legal(nO)) continue; int nc=evalc(nO,g,false); double Tm=T0*(1-(double)(it%RS)/RS)+0.02;
    if(nc<=c || exp((c-nc)/Tm)>(rng()%1000000)/1e6){o=nO;G=g;c=nc;}
    if(it%RS==RS-1){o=bo;G=bG;c=best;}
    if(c<best){best=c;bo=o;bG=G; fprintf(stderr,"it %ld best %d\n",it,best);
      if(best==0){ for(int i=0;i<n;i++)printf("%d ",G[i]); printf("\n"); for(auto&y:o)printf("%d %d %d %d %d\n",y.u,y.a,y.ca,y.b,y.cb); fflush(stdout); return 0;} }
  } fprintf(stderr,"final best %d\n",best); setenv("DUMPX","1",1); int gb2; evalc(bo,bG,true,&gb2); fprintf(stderr,"garbage bad %d\n",gb2); for(auto&y:bo)fprintf(stderr,"%d %d %d %d %d\n",y.u,y.a,y.ca,y.b,y.cb);}
