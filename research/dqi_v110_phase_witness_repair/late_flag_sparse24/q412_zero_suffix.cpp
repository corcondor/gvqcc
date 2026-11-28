#include "../joint_next/native.hpp"
using V=uint64_t;
int main(int ac,char**av){Reader r(av[1]);mt19937_64 rng(atoi(av[2])); map<L,V> flips;
if(ac>3){ifstream f(av[3]);L g;int j=0;while(f>>g && j<32){flips[g]|=1ull<<(2*j+1);j++;}assert(j>0);}
constexpr V paired=0x5555555555555555ull;auto draw=[&](){V t=rng()&paired;return t|(t<<1);};
vector<L> live;
vector<V>q(r.Q),b(r.B),st{~V(0)};for(auto p:r.regs){U n,l;memcpy(&n,p.ptr,4);memcpy(&l,p.ptr+4,4);if(p.ptr[8]=='E')for(U j=0;j<l;j++){U v;memcpy(&v,p.ptr+8+n+4*j,4);b[v&0x7fffffff]=draw();}}V ph=0,co=0,phCut=0;L ct=0;map<L,V> milestones;for(L i=0;i<r.counts[0];i++){auto g=r.read(i);int op=g.op&127;V k=st.back();if(g.op==129){st.push_back(k&((g.cond>>31)?~b[g.cond&0x7fffffff]:b[g.cond&0x7fffffff]));continue;}if(g.op==1){st.pop_back();continue;}if(g.op&128)k&=((g.cond>>31)?~b[g.cond&0x7fffffff]:b[g.cond&0x7fffffff]);U a=g.a,d=g.b,t=g.t;V z,old=ph;switch(op){case 17:q[a]^=k;break;case 18:q[a]&=~k;break;case 33:q[d]^=k&q[a];break;case 34:z=k&(q[a]^q[d]);q[a]^=z;q[d]^=z;break;case 49:q[t]^=k&q[a]&q[d];break;case 50:z=k&q[a]&(q[d]^q[t]);q[d]^=z;q[t]^=z;break;case 80:z=draw();if(i>=429963926)z&=paired;if(i>422116711&&(k&q[a]))live.push_back(i);if(auto a=flips.find(i);a!=flips.end())z^=a->second;b[g.bit]=(b[g.bit]&~k)|(z&k);ph^=k&z&q[a];q[a]&=~k;if(i==422116711)co=z;break;case 64:b[g.bit]&=~k;break;case 65:b[g.bit]|=k;break;case 66:b[g.bit]^=k;break;case 0:ph^=k;break;case 16:ph^=k&q[a];break;case 32:ph^=k&q[a]&q[d];break;case 48:ph^=k&q[a]&q[d]&q[t];break;}if(i>=422116711&&ph!=old)ct++;if(i==420507307||i==420546691||i==420682099||i==422116710||i==422116711){milestones[i]=ph;if(i==422116710)phCut=ph;}}
if(false){for(auto it=live.rbegin();it!=live.rend()&&it-live.rbegin()<32;it++)cout<<*it<<'\n';return 0;}
 V dif=(ph^(ph>>1))&paired;
 cout<<"paired final phase differences "<<__builtin_popcountll(dif)<<" / "<<32<<"\n";
 int idx=0;for(const auto &[g,mask]:flips)if((mask>>1)&dif)cout<<"sensitive late HMR "<<g<<"\n";
 cout<<"seed "<<av[2]<<" final "<<__builtin_popcountll(ph)<<" suffix "<<__builtin_popcountll(ph^phCut)<<" suffix^flagcoin "<<__builtin_popcountll(ph^phCut^co)<<" changing suffix gates "<<ct<<'\n';for(auto [i,x]:milestones)cout<<i<<' '<<__builtin_popcountll(x)<<" final diff "<<__builtin_popcountll(x^ph)<<'\n';}
