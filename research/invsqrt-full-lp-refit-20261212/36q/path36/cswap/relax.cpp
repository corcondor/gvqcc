// Relaxed CSWAP-network synthesis: shortest transposition sequence whose subsequence-products contain a target for every pattern.
#include <bits/stdc++.h>
using namespace std; typedef array<uint8_t,9> P; int n=9;
vector<vector<P>> T; vector<int> order_; int M; long nodes=0; vector<pair<int,int>> tr; vector<int> seq;
inline int dist(const P&a,const P&t){ uint8_t inv[9]; for(int i=0;i<9;i++) inv[a[i]]=i; bool vis[9]={0}; int c=0; for(int i=0;i<9;i++) if(!vis[i]){c++; int j=i; while(!vis[j]){vis[j]=1; j=inv[t[j]];}} return 9-c; }
uint64_t key(const P&a){ uint64_t k=0; for(int i=0;i<9;i++) k=k*16+a[i]; return k; }
bool covered(const vector<P>&A,int p){ unordered_set<uint64_t> s; for(auto&a:A) s.insert(key(a)); for(auto&t:T[p]) if(s.count(key(t))) return true; return false; }
bool dfs(vector<P>&A,int depth,int last){ nodes++; int r=M-depth;
  // bound
  bool all=true;
  for(int p:order_){ if(T[p].size()>64) continue; int best=99; for(auto&a:A){ for(auto&t:T[p]){ int d=dist(a,t); if(d<best){best=d; if(!best) break;} } if(!best) break; } if(best>r) return false; if(best) all=false; }
  if(all){ bool ok=true; for(int p=0;p<(int)T.size();p++) if(T[p].size()>64 && !covered(A,p)){ ok=false; break;} if(ok) return true; if(r==0) return false; }
  if(r==0) return false;
  for(int t=0;t<(int)tr.size();t++){ if(last>=0){ auto [a,b]=tr[last]; auto [c,d]=tr[t]; if(t==last) continue; bool disj=(a!=c&&a!=d&&b!=c&&b!=d); if(disj && t<last) continue; }
    vector<P> B=A; B.reserve(A.size()*2); unordered_set<uint64_t> s; for(auto&a:A) s.insert(key(a));
    for(auto&a:A){ P x=a; swap(x[tr[t].first],x[tr[t].second]); if(s.insert(key(x)).second) B.push_back(x);} 
    seq.push_back(t); if(dfs(B,depth+1,t)) return true; seq.pop_back(); }
  return false; }
int main(int argc,char**argv){ // input: json-ish via stdin: npat, then for each: cnt then perms
  int np; cin>>np; T.resize(np); for(int p=0;p<np;p++){ int c; cin>>c; for(int k=0;k<c;k++){ P x; for(int i=0;i<9;i++){int v; cin>>v; x[i]=v;} T[p].push_back(x);} }
  for(int i=0;i<9;i++) for(int j=i+1;j<9;j++) tr.push_back({i,j});
  for(int p=0;p<np;p++) order_.push_back(p); sort(order_.begin(),order_.end(),[&](int a,int b){return T[a].size()<T[b].size();});
  int m0=atoi(argv[1]), m1=atoi(argv[2]);
  for(M=m0;M<=m1;M++){ nodes=0; seq.clear(); P id; for(int i=0;i<9;i++) id[i]=i; vector<P> A{id}; auto t0=clock(); bool ok=dfs(A,0,-1);
    printf("m=%d %s nodes=%ld t=%.1fs",M,ok?"FEASIBLE":"infeasible",nodes,(clock()-t0)/1e6); if(ok){ printf(" seq:"); for(int t:seq) printf(" (%d,%d)",tr[t].first,tr[t].second);} printf("\n"); fflush(stdout); if(ok) break; } }
