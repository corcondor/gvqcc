#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64;
int P,NW; vector<vector<u64>> A,B; int Z=-1; int ZM=0; int L; vector<int> G; mt19937_64 rng;
inline void app(u64*s,int U,int W){u64 f=0;for(int i=0;i<NW;i++)if(W>>i&1)f^=s[i];for(int i=0;i<NW;i++)if(U>>i&1)s[i]^=f;}
bool legal(const vector<pair<int,int>>&o){int av=ZM;for(auto&[U,W]:o){if(!U||!W)return false;
 if(__builtin_popcount(U&W)%2==0){ av&=~(U|W); continue;}
 int c=U&~W&av; if(c&&!(U&W&ZM)){ av&=~(U|W); continue;} return false;} return true;}
bool ginv(const vector<int>&g){ vector<int> a=g; int r=0; for(int c=0;c<NW;c++){int p=-1;for(int i=r;i<NW;i++)if(a[i]>>c&1){p=i;break;} if(p<0)return false; swap(a[r],a[p]); for(int i=0;i<NW;i++)if(i!=r&&(a[i]>>c&1))a[i]^=a[r]; r++;} return true;}
int BEST_;
void rec(int p,int k,u64*s,const vector<pair<int,int>>&o){
  if(k==L){int c=0;for(int i=0;i<NW;i++)if(!(ZM>>i&1)&&s[i]!=B[p][i])c+=1+__builtin_popcountll(s[i]^B[p][i])/16; if(c<BEST_)BEST_=c; return;}
  if(BEST_==0) return; rec(p,k+1,s,o); u64 t[16]; memcpy(t,s,sizeof(u64)*NW); app(t,o[k].first,o[k].second); rec(p,k+1,t,o);}
int costp(int p,const vector<pair<int,int>>&o,const vector<int>&g){u64 a0[16];for(int i=0;i<NW;i++){u64 v=0;for(int j=0;j<NW;j++)if(g[i]>>j&1)v^=A[p][j];a0[i]=v;}
 BEST_=1<<20; rec(p,0,a0,o); return BEST_;}
int cost(const vector<pair<int,int>>&o,const vector<int>&g){int t=0;for(int p=0;p<P;p++)t+=costp(p,o,g);return t;}
int main(int argc,char**argv){ long iters=atol(argv[1]); if(getenv("ZW")){char*q=getenv("ZW");char*t=strtok(q,",");while(t){int z=atoi(t);if(z>=0)ZM|=1<<z;t=strtok(0,",");}} rng.seed(atoi(argv[2])); int del=atoi(argv[3]); double T0=atof(argv[4]);
 cin>>P>>NW;A.assign(P,vector<u64>(NW));B=A;for(auto*M:{&A,&B})for(int p=0;p<P;p++)for(int i=0;i<NW;i++)cin>>(*M)[p][i];
 FILE*f=fopen(argv[5],"r"); G.resize(NW); for(int i=0;i<NW;i++)fscanf(f,"%d",&G[i]); vector<pair<int,int>> o; int u,w; while(fscanf(f,"%d %d",&u,&w)==2)o.push_back({u,w});
 L=o.size(); fprintf(stderr,"loaded L=%d legal=%d cost=%d\n",L,legal(o),cost(o,G));
 if(del>=0){o.erase(o.begin()+del); L--;}
 int c=cost(o,G),best=c; fprintf(stderr,"start L=%d cost %d\n",L,c);
 for(long it=0;it<iters;it++){ auto n=o; auto g=G; int r=rng()%6; int k=rng()%L;
   if(r==0){ n[k].first^=1<<(rng()%NW);} else if(r==1){ n[k].second^=1<<(rng()%NW);} else if(r==2){int i=rng()%NW,j=rng()%NW; if(i==j||(ZM>>i&1)||(ZM>>j&1))continue; g[i]^=g[j];}
   else if(r==3){int j=rng()%L; swap(n[k],n[j]);} else if(r==4){ int a=rng()%NW,b=rng()%NW; if(a==b)continue; n[k]={1<<a|1<<b,1<<a|1<<b}; }
   else { // conjugate op k by elementary CX (i^=j) : u'=M u, w'=w M^-1 (M=M^-1)
     int i=rng()%NW,j=rng()%NW; if(i==j||(ZM>>i&1)||(ZM>>j&1))continue; int U=n[k].first,W=n[k].second; if(U>>j&1)U^=1<<i; if(W>>i&1)W^=1<<j; n[k]={U,W}; }
   if(!legal(n)||(r==2&&!ginv(g)))continue; int nc=cost(n,g); double T=T0*(1-(double)it/iters)+0.01;
   if(nc<=c || exp((c-nc)/T)>(rng()%1000000)/1e6){o=n;G=g;c=nc;}
   if(c<best){best=c;fprintf(stderr,"it %ld best %d\n",it,best); if(best==0){for(int i=0;i<NW;i++)printf("%d ",G[i]);printf("\n");for(auto&x:o)printf("%d %d ",x.first,x.second);printf("\n");fflush(stdout);return 0;}}
 } fprintf(stderr,"final best %d\n",best);}
