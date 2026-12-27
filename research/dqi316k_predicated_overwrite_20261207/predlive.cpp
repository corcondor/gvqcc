// Condition-indexed overwrite dominance (single-cube underapproximation).
// Every syntactic write starts a new SSA version, even if not executed.
// No correlation is assumed between different versions. All final c-bits live.
#include "native.hpp"
constexpr int K=16; using Lit=uint64_t;
struct Cube { uint8_t n=255; array<Lit,K> a{}; bool none()const{return n==255;} };
Cube top(){Cube x;x.n=0;return x;}
Cube add(Cube x,Lit l){if(x.none())return x;int i=0;while(i<x.n&&x.a[i]<l)i++;if(i<x.n&&x.a[i]==l)return x;if((i<x.n&&x.a[i]==(l^1))||(i>0&&x.a[i-1]==(l^1)))return Cube{};if(x.n==K)return Cube{};for(int j=x.n;j>i;j--)x.a[j]=x.a[j-1];x.a[i]=l;x.n++;return x;}
bool implies(const Cube& x,const Cube& y){if(x.none())return true;if(y.none())return false;int i=0,j=0;while(i<x.n&&j<y.n){if(x.a[i]<y.a[j])i++;else if(x.a[i]==y.a[j]){i++;j++;}else return false;}return j==y.n;}
bool disjoint(const Cube& x,const Cube& y){if(x.none()||y.none())return true;int i=0,j=0;while(i<x.n&&j<y.n){if((x.a[i]^1)==y.a[j])return true;if(x.a[i]<y.a[j])i++;else j++;}return false;}
Cube overwrite(Cube d,const Cube& g){if(implies(d,g))return g;if(implies(g,d))return d;if(d.n==g.n&&d.n!=255){int i=0;while(i<d.n&&d.a[i]==g.a[i])i++;if(i<d.n&&(d.a[i]^1)==g.a[i]){bool same=true;for(int j=i+1;j<d.n;j++)same&=d.a[j]==g.a[j];if(same){for(int j=i+1;j<d.n;j++)d.a[j-1]=d.a[j];d.n--;return d;}}}return d.n<=g.n?d:g;}
Cube read_at(Cube d,const Cube& g){if(disjoint(d,g))return d;if(implies(d,g))return Cube{};for(int j=0;j<g.n;j++){bool has=false;for(int i=0;i<d.n;i++)has|=d.a[i]==g.a[j];if(!has)return add(d,g.a[j]^1);}assert(false);return Cube{};}
struct Back{Reader&r;L idx[12]={};Back(Reader&x):r(x){for(int k=2;k<=9;k++)idx[k]=r.P[k].len/4;}U get(int i){assert(idx[i]);U x;memcpy(&x,r.P[i].ptr+4*--idx[i],4);return x;}Gate read(L i){Gate g;g.op=(unsigned char)r.P[1].ptr[i];int n=(g.op&48)>>4,base=g.op&127;if(n==3){g.a=get(2);g.b=get(3);g.t=get(4);}else if(n==2){g.a=get(5);g.b=get(6);}else if(n==1)g.a=get(7);if((g.op&64)&&base!=6&&base!=7)g.bit=get(8);if(g.op&128)g.cond=get(9);return g;}};
bool writes(int o){return o==64||o==65||o==66||o==80;}
int main(int argc,char**argv){assert(argc==3);Reader r(argv[1]);L N=r.counts[0];assert(r.Q==900&&N==159020662);vector<U> ver(r.B);auto lit=[&](U b){U id=b&0x7fffffff;assert(id<r.B);return ((uint64_t(id)<<32|ver[id])<<1)|(b>>31);};vector<Lit> scopes;vector<pair<L,Lit>> pops;L freq[256]={};
 for(L i=0;i<N;i++){auto g=r.read(i);int o=g.op&127;if(g.op==129){assert(scopes.size()<K-1);scopes.push_back(lit(g.cond));}else if(g.op==1){assert(!scopes.empty());pops.emplace_back(i,scopes.back());scopes.pop_back();}else if(writes(o)){assert(g.bit<r.B);ver[g.bit]++;}else if(g.op&64&&o!=6&&o!=7){cerr<<"Unsupported bit op "<<int(g.op)<<'\n';return 2;}}assert(scopes.empty());r.reset();
 vector<Cube> dead(r.B);vector<Cube> paths;Cube path=top();vector<unsigned char> drop(N);Back back(r);size_t popidx=pops.size();L removed=0,unreachable=0,subsumed=0;
 for(L j=N;j>0;){L i=--j;Gate g=back.read(i);int o=g.op&127;bool gd=g.op&128;if(g.op==1){assert(popidx&&pops[popidx-1].first==i);paths.push_back(path);path=add(path,pops[--popidx].second);continue;}if(g.op==129){assert(!paths.empty());path=paths.back();paths.pop_back();auto b=g.cond&0x7fffffff;dead[b]=read_at(dead[b],path);continue;}
 if(writes(o)){assert(ver[g.bit]);--ver[g.bit];}Cube guard=gd?add(path,lit(g.cond)):path;
 if(o==64||o==65||o==66){if(implies(guard,dead[g.bit])){drop[i]=1;freq[g.op]++;removed++;if(guard.none())unreachable++;else subsumed++;continue;}if(o!=66)dead[g.bit]=overwrite(dead[g.bit],guard);}
 else if(o==80)dead[g.bit]=overwrite(dead[g.bit],guard);
 if(gd)dead[g.cond&0x7fffffff]=read_at(dead[g.cond&0x7fffffff],path);
 }
 assert(paths.empty()&&popidx==0);for(auto v:ver)assert(!v);for(int k=2;k<=9;k++)assert(!back.idx[k]);
 cout<<"predlive additional stores="<<removed<<" unreachable="<<unreachable<<" subsumed="<<subsumed<<" scopes="<<pops.size()<<endl;for(int k=0;k<256;k++)if(freq[k])cout<<k<<" "<<freq[k]<<'\n';Writer w(r,r.B);for(L i=0;i<N;i++){Gate g=r.read(i);if(!drop[i])w.put(g);}assert(w.ops.size()==N-removed);w.write(argv[2]);cout<<"new_ops="<<w.ops.size()<<endl;
}
