// SA with fixed pattern->subset codewords. args: iters seed T0 codefile [L] ; env ZW fresh list ; stdin sig
#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64;
int P,NW,L,ZM=0; vector<vector<u64>> A,B; vector<int> C; mt19937_64 rng;
inline void app(u64*s,int U,int W){u64 f=0;for(int i=0;i<NW;i++)if(W>>i&1)f^=s[i];for(int i=0;i<NW;i++)if(U>>i&1)s[i]^=f;}
bool legal(const vector<pair<int,int>>&o){int av=ZM;for(auto&[U,W]:o){if(!U||!W)return false;
 if(__builtin_popcount(U&W)%2==0){ av&=~(U|W); continue;}
 int c=U&~W&av; if(c&&!(U&W&ZM)){ av&=~(U|W); continue;} return false;} return true;}
bool ginv(const vector<int>&g){ vector<int> a=g; int r=0; for(int c=0;c<NW;c++){int p=-1;for(int i=r;i<NW;i++)if(a[i]>>c&1){p=i;break;} if(p<0)return false; swap(a[r],a[p]); for(int i=0;i<NW;i++)if(i!=r&&(a[i]>>c&1))a[i]^=a[r]; r++;} return true;}
int cost(const vector<pair<int,int>>&o,const vector<int>&g){int t=0; for(int p=0;p<P;p++){u64 s[16];for(int i=0;i<NW;i++){u64 v=0;for(int j=0;j<NW;j++)if(g[i]>>j&1)v^=A[p][j];s[i]=v;}
  for(int k=0;k<L;k++) if(C[p]>>k&1) app(s,o[k].first,o[k].second);
  for(int i=0;i<NW;i++) if(!(ZM>>i&1)&&s[i]!=B[p][i]) t+=1+__builtin_popcountll(s[i]^B[p][i])/16;} return t;}
int main(int argc,char**argv){ long iters=atol(argv[1]); rng.seed(atoi(argv[2])); double T0=atof(argv[3]);
 if(getenv("ZW")){char*q=getenv("ZW");char*t=strtok(q,",");while(t){int z=atoi(t);if(z>=0)ZM|=1<<z;t=strtok(0,",");}}
 cin>>P>>NW;A.assign(P,vector<u64>(NW));B=A;for(auto*M:{&A,&B})for(int p=0;p<P;p++)for(int i=0;i<NW;i++)cin>>(*M)[p][i];
 ifstream cf(argv[4]); C.assign(P,0); for(int p=0;p<P;p++){string s;cf>>s; L=s.size(); for(int b=0;b<L;b++) if(s[b]=='1') C[p]|=1<<b;}
 vector<int> G(NW); for(int i=0;i<NW;i++)G[i]=1<<i; vector<pair<int,int>> o(L);
 auto rsw=[&](){int a,b; do{a=rng()%NW;b=rng()%NW;}while(a==b||(ZM>>a&1)||(ZM>>b&1)); return make_pair(1<<a|1<<b,1<<a|1<<b);};
 for(int k=0;k<L;k++) o[k]=rsw();
 if(getenv("INIT")){FILE*f=fopen(getenv("INIT"),"r");for(int i=0;i<NW;i++)fscanf(f,"%d",&G[i]);for(int k=0;k<L;k++)fscanf(f,"%d %d",&o[k].first,&o[k].second);}
 if(getenv("DEL")){ vector<int> ds; char*q=strdup(getenv("DEL")); for(char*t=strtok(q,",");t;t=strtok(0,",")) ds.push_back(atoi(t)); sort(ds.rbegin(),ds.rend());
   for(int d:ds){ o.erase(o.begin()+d); for(int p=0;p<P;p++){ int lo=C[p]&((1<<d)-1), hi=C[p]>>(d+1); C[p]=lo|(hi<<d);} L--; } }
 int c=cost(o,G),best=c; long last=0; auto bo=o; auto bG=G; auto bC=C; long RS=getenv("RS")?atol(getenv("RS")):2000000; fprintf(stderr,"init cost %d legal %d\n",c,legal(o));
 for(long it=0;it<iters;it++){ auto n=o; auto g=G; int r=rng()%9; auto oc=C; int k=rng()%L;
   if(r==0){ n[k].first^=1<<(rng()%NW);} else if(r==1){ n[k].second^=1<<(rng()%NW);} else if(r==2){int i=rng()%NW,j=rng()%NW; if(i==j||(ZM>>i&1)||(ZM>>j&1))continue; g[i]^=g[j];}
   else if(r==3){ n[k]=rsw(); } else if(r==4){ int z=0; for(int i=0;i<NW;i++) if(ZM>>i&1) z=i; if(!ZM) continue; vector<int> zs; for(int i=0;i<NW;i++) if(ZM>>i&1) zs.push_back(i); z=zs[rng()%zs.size()];
       int W=0; while(__builtin_popcount(W)<2){int a=rng()%NW; if(!(ZM>>a&1)) W|=1<<a;} n[k]={1<<z,W}; }
   else if(r>=7){ int p=rng()%P; C[p]^=1<<k; } else { int i=rng()%NW,j=rng()%NW; if(i==j||(ZM>>i&1)||(ZM>>j&1))continue; for(int kk=0;kk<L;kk++){ if(r==5&&kk!=k) continue; int U=n[kk].first,W=n[kk].second; if(U>>j&1)U^=1<<i; if(W>>i&1)W^=1<<j; n[kk]={U,W};} if(r==6){ /* global conj: also G */ g[i]^=g[j]; } }
   if(!legal(n)||((r==2||r==6)&&!ginv(g))){C=oc;continue;} int nc=cost(n,g); double T=T0*(1-(double)(it%RS)/RS)+0.02;
   if(nc<=c || exp((c-nc)/T)>(rng()%1000000)/1e6){o=n;G=g;c=nc;} else C=oc;
   if(it%RS==RS-1){o=bo;G=bG;C=bC;c=best;} if(c<best){best=c;bo=o;bG=G;bC=C; fprintf(stderr,"it %ld best %d\n",it,best);last=it; if(best==0){for(int i=0;i<NW;i++)printf("%d ",G[i]);printf("\n");for(auto&x:o)printf("%d %d ",x.first,x.second);printf("\n");for(int p=0;p<P;p++){for(int b=0;b<L;b++)printf("%d",C[p]>>b&1);printf(" ");}printf("\n");fflush(stdout);return 0;}}
 } fprintf(stderr,"final best %d\n",best);
 { auto&o2=bo; auto&g=bG; C=bC; for(int p=0;p<P;p++){u64 s[16];for(int i=0;i<NW;i++){u64 v=0;for(int j=0;j<NW;j++)if(g[i]>>j&1)v^=A[p][j];s[i]=v;}
  for(int k=0;k<L;k++) if(C[p]>>k&1) app(s,o2[k].first,o2[k].second);
  for(int i=0;i<NW;i++) if(!(ZM>>i&1)&&s[i]!=B[p][i]) fprintf(stderr,"mismatch p%d w%d bits %d\n",p,i,__builtin_popcountll(s[i]^B[p][i]));}
  for(auto&x:o2)fprintf(stderr,"%d %d ",x.first,x.second); fprintf(stderr,"\n"); for(int p=0;p<P;p++){for(int b=0;b<L;b++)fprintf(stderr,"%d",C[p]>>b&1);fprintf(stderr," ");} fprintf(stderr,"\n");}}
