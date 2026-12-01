#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
struct V {U a[4]={}; V operator^(const V&v)const{return {{a[0]^v.a[0],a[1]^v.a[1],a[2]^v.a[2],a[3]^v.a[3]}};} V operator&(const V&v)const{return {{a[0]&v.a[0],a[1]&v.a[1],a[2]&v.a[2],a[3]&v.a[3]}};} bool operator==(const V&v)const{return !memcmp(a,v.a,sizeof(a));} bool bit(int i)const{return a[i/64]>>(i%64)&1;} int top()const{for(int i=3;i>=0;--i)if(a[i])return i*64+63-__builtin_clzll(a[i]);return -1;}};
struct B{V v;U mask;int pivot;};
int main(){ifstream in("snapshots.bin",ios::binary);ofstream out("relations.bin",ios::binary);uint32_t d,w;V q[37],old[37];q[36]={{~0ULL,~0ULL,~0ULL,~0ULL}};vector<tuple<U,int,int,int,int>> rs;long long nl=0,aff=0,full=0; int i=0;while(in.read((char*)&d,4)){in.read((char*)q,36*sizeof(V));if(i==0||memcmp(q,old,36*sizeof(V))){memcpy(old,q,36*sizeof(V));rs.clear();vector<B> basis;for(int j=36;j>=0;--j){V v=q[j];U m=1ULL<<j;for(auto &b:basis)if(v.bit(b.pivot)){v=v^b.v;m^=b.mask;}int p=v.top();if(p>=0){basis.push_back({v,m,p});}else {rs.emplace_back(m,255,255,255,255);}}
if(basis.size()==37)full++;
map<array<U,4>,vector<tuple<U,int,int>>> groups;
for(int a=0;a<36;a++)for(int b=0;b<a;b++){V v=q[a]&q[b];if(v.top()<0||v==q[a]||v==q[b])continue;U m=0;for(auto &bb:basis)if(v.bit(bb.pivot)){v=v^bb.v;m^=bb.mask;}if(v.top()<0 && (m&~((1ULL<<a)|(1ULL<<b)|(1ULL<<36))))rs.emplace_back(m,a,b,255,255);else if(v.top()>=0) {array<U,4> key={v.a[0],v.a[1],v.a[2],v.a[3]};auto &group=groups[key]; for(auto [m2,c,d]:group){U mm=m^m2; if(!(mm&~((1ULL<<a)|(1ULL<<b)|(1ULL<<c)|(1ULL<<d)|(1ULL<<36))))continue;rs.emplace_back(mm,a,b,c,d);}group.emplace_back(m,a,b);}}
}
uint32_t k=d==1?rs.size():0;out.write((char*)&k,4);for(int j=0;j<(int)k;j++){auto [m,a,b,c,e]=rs[j];out.write((char*)&m,8);unsigned char ab[4]={(unsigned char)a,(unsigned char)b,(unsigned char)c,(unsigned char)e};out.write((char*)ab,4);if(a==255)aff++;else nl++;}if(!in.read((char*)&w,4))break;out.write((char*)&w,4);i++;if(i%5000==0)cerr<<i<<" "<<nl<<"\n";}cerr<<"cuts "<<i+1<<" affine "<<aff<<" nonlinear "<<nl<<" unique full rank states "<<full<<"\n";}
