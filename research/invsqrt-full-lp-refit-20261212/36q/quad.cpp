// Is the selector target y (on sampled constraint rows) in span{1, wires, wire_i*wire_j} at each event point?
// usage: quad wires.bin U npts set.txt   (set.txt: S, then S indices, then S y bits)
#include <bits/stdc++.h>
using namespace std; typedef uint64_t u64;
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"rb"); long U=atol(argv[2]); int npts=atoi(argv[3]); long RB=(U+7)/8;
  ifstream st(argv[4]); int S; st>>S; vector<int> idx(S), y(S); for(auto&v:idx)st>>v; for(auto&v:y)st>>v;
  int W=(S+63)/64; vector<unsigned char> buf(36*RB); int hits=0;
  for(int p=0;p<npts;p++){
    if(fread(buf.data(),1,36*RB,f)!=(size_t)(36*RB)) return 1;
    vector<vector<u64>> w(36,vector<u64>(W,0));
    for(int r=0;r<36;r++) for(int k=0;k<S;k++){ long b=idx[k]; if(buf[r*RB+b/8]>>(b%8)&1) w[r][k/64]|=1ULL<<(k%64);}
    vector<vector<u64>> vecs; vecs.push_back(vector<u64>(W,~0ULL));
    for(int r=0;r<36;r++) vecs.push_back(w[r]);
    for(int i=0;i<36;i++) for(int j=i+1;j<36;j++){ vector<u64> v(W); for(int k=0;k<W;k++) v[k]=w[i][k]&w[j][k]; vecs.push_back(v);}
    if(S%64) for(auto&v:vecs) v[W-1]&=(1ULL<<(S%64))-1;
    vector<u64> yy(W,0); for(int k=0;k<S;k++) if(y[k]) yy[k/64]|=1ULL<<(k%64);
    vector<vector<u64>> basis; vector<int> piv;
    for(auto v:vecs){ for(size_t b=0;b<basis.size();b++) if(v[piv[b]/64]>>(piv[b]%64)&1) for(int k=0;k<W;k++) v[k]^=basis[b][k];
      int pb=-1; for(int k=0;k<W&&pb<0;k++) if(v[k]) pb=k*64+__builtin_ctzll(v[k]); if(pb>=0){basis.push_back(v);piv.push_back(pb);} }
    for(size_t b=0;b<basis.size();b++) if(yy[piv[b]/64]>>(piv[b]%64)&1) for(int k=0;k<W;k++) yy[k]^=basis[b][k];
    bool in=true; for(int k=0;k<W;k++) if(yy[k]) in=false;
    if(in){hits++; printf("point %d rank %zu IN-SPAN\n",p,basis.size());}
    if(p%500==0){printf("progress %d rank %zu\n",p,basis.size()); fflush(stdout);}
  }
  printf("done hits %d\n",hits);
}
