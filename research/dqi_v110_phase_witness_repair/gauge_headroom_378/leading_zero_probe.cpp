#include "../joint_next/native.hpp"
using V=uint64_t;
int mul(int a,int b){int r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&4096)a^=0x1053;}return r;}
int main(int ac,char**av){Reader r(av[1]);int seed=ac>3?atoi(av[3]):1234;mt19937_64 rng(seed);vector<U>S(840),E(49140);for(auto p:r.regs){U n,l;memcpy(&n,p.ptr,4);memcpy(&l,p.ptr+4,4);string name(p.ptr+8,n);int j=stoi(name.substr(1));for(U k=0;k<l;k++){U v;memcpy(&v,p.ptr+8+n+4*k,4);v&=0x7fffffff;(name[0]=='S'?S:E)[12*j+k]=v;}}vector<V>q(r.Q),b(r.B),st{~V(0)};
auto paircoins=[&](){V t=rng() & 0x5555555555555555ull;return t|(t<<1);};
for(auto j:E)b[j]=paircoins();
auto power=[](int x,int n){int a=1;for(;n;n>>=1,x=mul(x,x))if(n&1)a=mul(a,x);return a;};
for(int j=0;j<32;j++){set<int> roots;if(j==0){for(int i=1;i<=35;i++)roots.insert(i);}else while(roots.size()<35) roots.insert(1+rng()%4095);
 int s[70]={}; int sc=j==0?1:1+rng()%4095;
 for(int x:roots){int d=x;for(int y:roots)if(x!=y)d=mul(d,x^y);
  int a=mul(sc,power(d,4094));assert(a);for(int i=0;i<70;i++){a=mul(a,x);s[i]^=a;}}
 for(int k=0;k<34;k++)assert(!s[k]);assert(s[34]==sc);
 for(int w=0;w<70;w++)for(int i=0;i<12;i++)if(s[w]>>i&1)q[S[12*w+i]]|=1ull<<(2*j+1);}
V ph=0,qflag=0,qend=0;
for(L i=0;i<r.counts[0];i++){if(i==420682100)qflag=q[548];if(i==422116711)qend=q[548];auto g=r.read(i);if(i==420682099||i==422116711)cerr<<"op "<<i<<" "<<int(g.op)<<" q "<<g.a<<" "<<g.b<<" "<<g.t<<"\n";int op=g.op&127;V k=st.back();if(g.op==129){st.push_back(k&((g.cond>>31)?~b[g.cond&0x7fffffff]:b[g.cond&0x7fffffff]));continue;}if(g.op==1){st.pop_back();continue;}if(g.op&128)k&=((g.cond>>31)?~b[g.cond&0x7fffffff]:b[g.cond&0x7fffffff]);U a=g.a,d=g.b,t=g.t;V z;switch(op){case 17:q[a]^=k;break;case 18:q[a]&=~k;break;case 33:q[d]^=k&q[a];break;case 34:z=k&(q[a]^q[d]);q[a]^=z;q[d]^=z;break;case 49:q[t]^=k&q[a]&q[d];break;case 50:z=k&q[a]&(q[d]^q[t]);q[d]^=z;q[t]^=z;break;case 80:z=paircoins();b[g.bit]=(b[g.bit]&~k)|(z&k);ph ^= k&z&q[a];q[a]&=~k;break;case 64:b[g.bit]&=~k;break;case 65:b[g.bit]|=k;break;case 66:b[g.bit]^=k;break;case 0:ph^=k;break;case 16:ph^=k&q[a];break;case 32:ph^=k&q[a]&q[d];break;case 48:ph^=k&q[a]&q[d]&q[t];break;}}
V zero=0x5555555555555555ull, nz=~zero;
auto pop=[](V a){return __builtin_popcountll(a);};
cout<<"seed "<<seed<<" total flag wrong "<<pop(qflag^zero)<<" nonzero false positive "<<pop(qflag&nz)<<" zero missed "<<pop(~qflag&zero)<<" disagreements at end "<<pop(qflag^qend)
 <<" zero shadow one "<<pop(ph&zero)<<" shadow-one nonzero partner flagged "<<pop((ph&zero)<<1&qflag)<<"\n";
}
