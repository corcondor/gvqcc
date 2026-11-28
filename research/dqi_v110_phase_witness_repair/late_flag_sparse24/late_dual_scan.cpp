#include "../joint_next/native.hpp"
using V=uint64_t;
int mul(int a,int b){int r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&4096)a^=0x1053;}return r;}
int main(int ac,char**av){Reader r(av[1]);int seed=ac>3?atoi(av[3]):1234;mt19937_64 rng(seed);vector<U>S(840),E(49140);for(auto p:r.regs){U n,l;memcpy(&n,p.ptr,4);memcpy(&l,p.ptr+4,4);string name(p.ptr+8,n);int j=stoi(name.substr(1));for(U k=0;k<l;k++){U v;memcpy(&v,p.ptr+8+n+4*k,4);v&=0x7fffffff;(name[0]=='S'?S:E)[12*j+k]=v;}}vector<V>q(r.Q),b(r.B),st{~V(0)};
constexpr V truth=0x5555555555555555ull;
auto paircoins=[&](){V t=rng() & truth;return t|(t<<1);};
for(auto j:E)b[j]=paircoins();
auto power=[](int x,int n){int a=1;for(;n;n>>=1,x=mul(x,x))if(n&1)a=mul(a,x);return a;};
for(int lane=0;lane<32;lane++){
 int w=lane<16?35:(lane%16)*2+1;
 set<int> ps;while((int)ps.size()<w)ps.insert(1+rng()%4095);int s[70]={};
 for(int x:ps){int a=1+rng()%4095;if(lane<16){int d=x;for(int y:ps)if(x!=y)d=mul(d,x^y);a=power(d,4094);}
  for(int j=0;j<70;j++){a=mul(a,x);s[j]^=a;}}
 if(lane<16){for(int j=0;j<34;j++)assert(!s[j]);assert(s[34]==1);}
 for(int j=0;j<70;j++)for(int k=0;k<12;k++)if(s[j]>>k&1)q[S[12*j+k]]|=V(1)<<(2*lane+1);
}
struct Row{int single=0,dual=0;};
unordered_map<V,int> h;h.reserve(2048);Row count{};
bool armed=false;L ls=0,ld=0,ns=0,nd=0;long long q548_mismatch=-1;
auto special=[&](V a){return a==truth||a==~truth;};
auto c=[&](V a){auto i=h.find(a);return i==h.end()?0:i->second;};
auto init=[&](){for(V a:q){count.single+=special(a);count.dual+=c(a^truth)+c(a^~truth);h[a]++;}armed=true;};
auto upd=[&](U i,L,V v){V a=q[i];if(a==v)return;if(armed){auto it=h.find(a);assert(it!=h.end());if(!--it->second)h.erase(it);count.single+=int(special(v))-int(special(a));count.dual+=c(v^truth)+c(v^~truth)-c(a^truth)-c(a^~truth);h[v]++;}q[i]=v;};
auto first_pair=[&](){for(U i=0;i<r.Q;i++)for(U j=0;j<i;j++)if(special(q[i]^q[j]))return pair<U,U>{j,i};return pair<U,U>{900,900};};
for(L i=0;i<r.counts[0];i++){if(i==420682100)q548_mismatch=__builtin_popcountll(q[548]^truth);
 if(i==422116712)init();
 if(armed){if(count.single){ls=i;ns++;}if(count.dual){ld=i;nd++;}}
 if(i==429963926){auto p=first_pair();cerr<<"last dual "<<p.first<<" "<<p.second<<"\n";for(U j=0;j<r.Q;j++)if(special(q[j]))cerr<<"last single "<<j<<" invert "<<(q[j]==~truth)<<"\n";}
 auto g=r.read(i);if(i>=429963923&&i<=429963928)cerr<<i<<" "<<int(g.op)<<" "<<g.a<<" "<<g.b<<" "<<g.t<<" "<<g.bit<<" "<<g.cond<<"\n";int op=g.op&127;V k=st.back();if(g.op==129){st.push_back(k&((g.cond>>31)?~b[g.cond&0x7fffffff]:b[g.cond&0x7fffffff]));continue;}if(g.op==1){st.pop_back();continue;}if(g.op&128)k&=((g.cond>>31)?~b[g.cond&0x7fffffff]:b[g.cond&0x7fffffff]);U a=g.a,d=g.b,t=g.t;V z;switch(op){case 17:upd(a,i,q[a]^k);break;case 18:upd(a,i,q[a]&~k);break;case 33:upd(d,i,q[d]^(k&q[a]));break;case 34:z=k&(q[a]^q[d]);upd(a,i,q[a]^z);upd(d,i,q[d]^z);break;case 49:upd(t,i,q[t]^(k&q[a]&q[d]));break;case 50:z=k&q[a]&(q[d]^q[t]);upd(d,i,q[d]^z);upd(t,i,q[t]^z);break;case 80:z=paircoins();b[g.bit]=(b[g.bit]&~k)|(z&k);upd(a,i,q[a]&~k);break;case 64:b[g.bit]&=~k;break;case 65:b[g.bit]|=k;break;case 66:b[g.bit]^=k;break;}}
cout<<"seed "<<seed<<" flag errors "<<q548_mismatch<<" post-HMR opportunities "
<<r.counts[0]-422116712<<" one-wire checkpoints "<<ns<<" latest "<<ls
<<" pair checkpoints "<<nd<<" latest "<<ld<<" nops "<<r.counts[0]<<'\n';
}
