#include <bits/stdc++.h>
using namespace std;
int n,P,L; vector<array<uint32_t,16>> M; vector<pair<int,int>> tr; mt19937_64 rng;
int best[16];
void dfs(int k,array<uint8_t,16>&pi,const vector<int>&w){
  for(int p=0;p<P;p++){ if(!best[p]) continue; int c=0; for(int j=0;j<n;j++) if(!((M[p][j]>>pi[j])&1)) c++; if(c<best[p]) best[p]=c; }
  for(int i=k;i<L;i++){ auto [a,b]=tr[w[i]]; swap(pi[a],pi[b]); dfs(i+1,pi,w); swap(pi[a],pi[b]); }
}
int cost(const vector<int>&w){ for(int p=0;p<P;p++) best[p]=99; array<uint8_t,16> pi; for(int i=0;i<n;i++) pi[i]=i; dfs(0,pi,w); int s=0; for(int p=0;p<P;p++) s+=best[p]; return s; }
int main(int argc,char**argv){ L=atoi(argv[1]); long iters=atol(argv[2]); rng.seed(atol(argv[3])); double T0=atof(argv[4]);
  cin>>n>>P; M.resize(P); for(int p=0;p<P;p++) for(int j=0;j<n;j++) cin>>M[p][j];
  for(int i=0;i<n;i++) for(int j=i+1;j<n;j++) tr.push_back({i,j});
  vector<int> w(L); for(auto&x:w) x=rng()%tr.size(); int c=cost(w), bc=c; vector<int> bw=w;
  for(long it=0;it<iters;it++){ double T=T0*(1-(double)it/iters)+0.05; vector<int> v=w; int mv=rng()%3;
    if(mv==0) v[rng()%L]=rng()%tr.size(); else if(mv==1){int i=rng()%(L-1); swap(v[i],v[i+1]);} else { int i=rng()%L,j=rng()%L; swap(v[i],v[j]); v[rng()%L]=rng()%tr.size(); }
    int d=cost(v); if(d<=c || exp((c-d)/T)>(rng()%1000000)/1e6){ w=v;c=d; if(c<bc){bc=c;bw=w; printf("it %ld cost %d\n",it,bc); fflush(stdout); if(!bc) break;} }
    if(it%200000==0 && it){ w=bw; c=bc; }
  }
  printf("best %d :",bc); for(int x:bw) printf(" (%d,%d)",tr[x].first,tr[x].second); printf("\n"); }
