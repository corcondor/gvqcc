// Exact subset enumeration; linear signatures are filters only.
// Original circuit builder Syed Asad Ali (Apache-2.0). Retain NOTICE/LICENSE.
#include <bits/stdc++.h>
using namespace std; using U=uint64_t;
struct Sig{U a,b; bool operator==(const Sig& x)const{return a==x.a&&b==x.b;} Sig operator^(const Sig&x)const{return {a^x.a,b^x.b};}};
struct Hash{size_t operator()(Sig x)const{U v=x.a^std::rotl(x.b,23);v^=v>>30;v*=0xbf58476d1ce4e5b9ULL;v^=v>>27;v*=0x94d049bb133111ebULL;return v^(v>>31);}};
Sig a[56];unordered_set<Sig,Hash> cols;U ntest[7]={},hits[7]={};ofstream out;
void dfs(int i,int n,U mask,Sig z){for(int j=i;j<56;j++){auto w=z^a[j];U m=mask|(1ULL<<j);ntest[n]++;if(cols.count(w)){hits[n]++;out.write((char*)&m,8);}if(n<6)dfs(j+1,n+1,m,w);}}
int main(int argc,char**argv){if(argc!=3)return 1;ifstream in(argv[1],ios::binary);out.open(argv[2],ios::binary);U n;in.read((char*)&n,8);in.read((char*)a,sizeof(a));cols.reserve(2*n);for(U i=0;i<n;i++){Sig s;in.read((char*)&s,16);cols.insert(s);}dfs(0,1,0,{0,0});for(int i=1;i<=6;i++)cout<<i<<" "<<ntest[i]<<" "<<hits[i]<<"\n";}
