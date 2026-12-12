// Exact search: target = A + N*L1*L2 + M*L3 (two products: p1=L1L2, p2=(L3')(M) form), over reachable tuples.
#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64; const int W=8;
typedef array<u64,W> V;
int R; vector<int> keys; V tgt; V var[11]; // var[0]=const
V aff(int m){V r{}; for(int i=0;i<11;i++) if(m>>i&1) for(int w=0;w<W;w++) r[w]^=var[i][w]; return r;}
V mul(const V&a,const V&b){V r; for(int w=0;w<W;w++) r[w]=a[w]&b[w]; return r;}
struct B{ vector<V> v; vector<int> p; bool red(V&x){ for(size_t k=0;k<v.size();k++) if(x[p[k]>>6]>>(p[k]&63)&1) for(int w=0;w<W;w++) x[w]^=v[k][w]; for(int w=0;w<W;w++) if(x[w]) return true; return false;}
  void add(V x){ if(red(x)){ for(int w=0;w<W;w++) if(x[w]){p.push_back(w*64+__builtin_ctzll(x[w])); break;} v.push_back(x);} } };
int main(int argc,char**argv){ int col=atoi(argv[1]); ifstream f("/tmp/r10tab.txt"); int k,a1,a2; R=0; vector<array<int,3>> rows;
  while(f>>k>>a1>>a2) rows.push_back({k,a1,a2}); R=rows.size(); fprintf(stderr,"R=%d\n",R);
  for(int i=0;i<11;i++) var[i]=V{}; tgt=V{};
  for(int r=0;r<R;r++){ var[0][r>>6]|=1ULL<<(r&63); for(int i=0;i<10;i++) if(rows[r][0]>>i&1) var[i+1][r>>6]|=1ULL<<(r&63); if(rows[r][col]) tgt[r>>6]|=1ULL<<(r&63);}
  long sols=0;
  for(int m=2;m<2048;m++){ V Mv=aff(m); B b0; b0.add(var[0]); for(int i=1;i<11;i++) b0.add(var[i]); b0.add(Mv); for(int i=1;i<11;i++) b0.add(mul(Mv,var[i]));
    V r=tgt; if(!b0.red(r)){ printf("in base span M=%d\n",m); sols++; continue;}
    for(int g=0;g<2;g++){ V Nv=Mv; if(g) for(int w=0;w<W;w++) Nv[w]^=var[0][w];
      for(int l=2;l<2048;l++){ V L1=mul(Nv,aff(l)); B b=b0; b.add(L1); for(int i=1;i<11;i++) b.add(mul(L1,var[i])); V x=tgt; if(!b.red(x)){ if(sols<20) printf("SOL M=%d gamma=%d L1=%d\n",m,g,l); sols++; } } } }
  printf("total %ld\n",sols); }
