// Exact minimum-product search: can outputs O be obtained in span{1,V,p1..pk}, p_j = L*M with L,M in span{1,V,p1..p_{j-1}}?
// Vectors over R reachable tuples (R<=128). DFS with dedup of candidate products mod current span; last step via linear test.
#include <bits/stdc++.h>
using namespace std; typedef unsigned __int128 V; int R; V FULL;
struct Span{ vector<V> b; vector<int> piv;
  V red(V x) const { for(size_t i=0;i<b.size();i++) if((x>>piv[i])&1) x^=b[i]; return x;}
  bool add(V x){ x=red(x); if(!x) return false; int p=0; while(!((x>>p)&1)) p++; for(auto&y:b) if((y>>p)&1) y^=x; b.push_back(x); piv.push_back(p); return true;}
  vector<V> elems() const { vector<V> e(1,0); for(auto v:b){ size_t n=e.size(); for(size_t i=0;i<n;i++) e.push_back(e[i]^v);} return e; } };
vector<V> O; long nodes=0; vector<pair<V,V>> path;
int rankmod(const Span&S){ Span T=S; int r=0; for(auto o:O) r+=T.add(o); return r; }
bool lastStep(const Span&S){ // need single p=L*M with O in S+<p>
  Span T=S; V r=0; int c=0; for(auto o:O){ V x=T.red(o); if(x){ if(!c){T.add(x); r=x; c=1;} else return false; } }
  if(!c) return true; auto E=S.elems();
  for(V L:E){ if(!L) continue; Span U=S; for(V v:S.b) U.add(L&v); U.add(L&FULL); if(!U.red(r)){ path.push_back({L,0}); return true;} } return false; }
bool dfs(const Span&S,int k){ nodes++; int need=rankmod(S); if(need==0) return true; if(need>k) return false; if(k==1) return lastStep(S);
  auto E=S.elems(); unordered_set<unsigned long long> seen; vector<V> cand;
  for(size_t i=0;i<E.size();i++) for(size_t j=i+1;j<E.size();j++){ V p=S.red(E[i]&E[j]); if(!p) continue; unsigned long long h=(unsigned long long)p^(unsigned long long)(p>>64)*0x9E3779B97F4A7C15ULL; if(seen.insert(h).second) cand.push_back(E[i]&E[j]); }
  if(k==path.size()+99) {} 
  for(V p:cand){ Span T=S; T.add(p); path.push_back({p,0}); if(dfs(T,k-1)) return true; path.pop_back(); }
  return false; }
int main(int argc,char**argv){ ifstream f(argv[1]); int nv,no; f>>nv>>no>>R; vector<pair<long,long>> rows(R); for(auto&r:rows) f>>r.first>>r.second;
  FULL=0; for(int r=0;r<R;r++) FULL|=(V)1<<r; Span S; S.add(FULL);
  for(int i=0;i<nv;i++){ V v=0; for(int r=0;r<R;r++) if(rows[r].first>>i&1) v|=(V)1<<r; S.add(v);} 
  for(int i=0;i<no;i++){ V v=0; for(int r=0;r<R;r++) if(rows[r].second>>i&1) v|=(V)1<<r; O.push_back(v);} 
  printf("R=%d dimS0=%zu need0=%d\n",R,S.b.size(),rankmod(S)); fflush(stdout);
  int kmax=atoi(argv[2]); for(int k=1;k<=kmax;k++){ nodes=0; path.clear(); bool ok=dfs(S,k); printf("k=%d %s nodes=%ld\n",k,ok?"FEASIBLE":"infeasible",nodes); fflush(stdout); if(ok) break; } }
