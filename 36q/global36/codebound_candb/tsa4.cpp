#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64;
int P,NW; vector<vector<u64>> A,B; int Z=1; // fresh-zero wire index
int L; vector<pair<int,int>> op; int NG=10; vector<pair<int,int>> G; // (U,W)
mt19937_64 rng;
inline void app(u64*s,int U,int W){u64 f=0;for(int i=0;i<NW;i++)if(W>>i&1)f^=s[i];for(int i=0;i<NW;i++)if(U>>i&1)s[i]^=f;}
bool legal(const vector<pair<int,int>>&o){bool z=true;for(auto&[U,W]:o){if(!U||!W)return false; int t=(U>>Z&1)||(W>>Z&1);
 if(__builtin_popcount(U&W)%2==0){ if(t) z=false; continue;}
 if(z && (U>>Z&1) && !(W>>Z&1)){z=false;continue;} return false;} return true;}
int BEST_; int bm_;
void rec(int p,int k,u64*s,const vector<pair<int,int>>&o){
  if(k==L){int c=0;for(int i=0;i<NW;i++)if(i!=Z&&s[i]!=B[p][i])c++; if(c<BEST_)BEST_=c; return;}
  if(BEST_==0) return;
  rec(p,k+1,s,o); u64 t[16]; memcpy(t,s,sizeof(u64)*NW); app(t,o[k].first,o[k].second); rec(p,k+1,t,o);}
int costp(int p,const vector<pair<int,int>>&o,int&bm){u64 a0[16];for(int i=0;i<NW;i++)a0[i]=A[p][i];for(auto&g:G)if(g.first!=g.second)a0[g.second]^=a0[g.first];
 BEST_=99; rec(p,0,a0,o); bm=0; return BEST_;}
int cost(const vector<pair<int,int>>&o){int t=0,bm;for(int p=0;p<P;p++)t+=costp(p,o,bm);return t;}
pair<int,int> rop(){ int r=rng()%3; int a,b; if(r==0){do{a=rng()%NW;b=rng()%NW;}while(a==b);return {1<<a|1<<b,1<<a|1<<b};}
 int U=rng()%((1<<NW)-1)+1, W=rng()%((1<<NW)-1)+1; return {U,W};}
int main(int argc,char**argv){L=atoi(argv[1]);long iters=atol(argv[2]);rng.seed(atoi(argv[3]));
 cin>>P>>NW;A.assign(P,vector<u64>(NW));B=A;for(auto*M:{&A,&B})for(int p=0;p<P;p++)for(int i=0;i<NW;i++)cin>>(*M)[p][i];
 if(argc>4){ // test given ops from argv[4..]
   vector<pair<int,int>> o; for(int i=4;i+1<argc;i+=2)o.push_back({atoi(argv[i]),atoi(argv[i+1])}); L=o.size();
   printf("legal %d cost %d\n",legal(o),cost(o)); for(int p=0;p<P;p++){int bm;int c=costp(p,o,bm);printf("p%d c%d m%x\n",p,c,bm);} return 0;}
 G.assign(NG,{0,0}); vector<pair<int,int>> o(L); do{for(auto&x:o)x=rop();}while(!legal(o));
 int c=cost(o),best=c; double T=2.0; long R=getenv("R")?atol(getenv("R")):iters;
 for(long it=0;it<iters;it++){ auto n=o; int k=rng()%L; int r=rng()%5; auto Gs=G;
   if(r==4){int j=rng()%NG; int a,b; do{a=rng()%NW;b=rng()%NW;}while(a==Z||b==Z); G[j]={a,b}; if(rng()%3==0)G[j]={0,0}; r=-1;}
   if(r==-1){} else if(r<2) n[k]=rop(); else if(r==2){ n[k].first^=1<<(rng()%NW);} else { n[k].second^=1<<(rng()%NW);}
   if(rng()%10==0){int j=rng()%L; swap(n[k],n[j]);}
   if(!legal(n)){G=Gs;continue;} int nc=cost(n);
   if(nc<=c || exp((c-nc)/T)>(rng()%1000000)/1e6){o=n;c=nc;} else G=Gs;
   if(c<best){best=c;fprintf(stderr,"it %ld best %d T %.3f |",it,best,T);for(auto&g:G)fprintf(stderr," G%d>%d",g.first,g.second);for(auto&x:o)fprintf(stderr," %d/%d",x.first,x.second);for(int p=0;p<P;p++){int bm;fprintf(stderr," %d",costp(p,o,bm));}fprintf(stderr,"\n"); if(best==0){for(auto&g:G)printf("G%d>%d ",g.first,g.second);for(auto&x:o)printf("%d %d ",x.first,x.second);printf("\n");fflush(stdout);return 0;}}
   T=max(0.05,2.0*(1-(double)(it%R)/R)); if(it%R==R-1){G.assign(NG,{0,0});do{for(auto&x:o)x=rop();}while(!legal(o));c=cost(o);}
 } printf("final best %d\n",best);}
