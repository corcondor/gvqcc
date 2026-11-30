// Additional independently selected inputs; upstream sources remain byte exact.
#define main upstream_main
#include "upstream/unified.cpp"
#undef main

int main(int argc,char**argv) {
 init(); assert(argc==2||argc==3);
 ofstream f(argv[1],ios::binary); assert(f);
 U batches=argc==3?stoul(argv[2]):4,nq=W,nb=B,n=512;
 f.write((char*)&batches,4); f.write((char*)&nq,4); f.write((char*)&nb,4);
 mt19937_64 rng(2026113011); int leading=0,roundtrips=0;
 for(U group=0;group<batches;group++) {
  vector<V> q(W),m(B); V phi{};
  for(int lane=0;lane<512;lane++) {
   int r=lane%36; vector<int> roots,amp; set<int> used; P p{1};
   for(int j=0;j<r;j++) {
    int k; do {k=rng()%4095;} while(!used.insert(k).second);
    roots.push_back(ex[k]); p=prod(p,P{1,inv(ex[k])});
   }
   for(int x:roots) {
    int e=1+rng()%4095;
    if(group%4==2) {
     P derivative(p.size()-1);
     for(int j=1;j<(int)p.size();j+=2) derivative[j-1]=p[j];
     e=inv(mul(x,eval(derivative,x))); // N=1; first r-1 syndromes zero.
    }
    amp.push_back(e);
   }
   P s(70); for(int j=0;j<r;j++) {
    int v=mul(amp[j],roots[j]);
    for(int k=0;k<70;k++){s[k]^=v;v=mul(v,roots[j]);}
   }
   auto [pc,a]=chart(s); assert(pc==p); assert(restore(pc,a)==s); roundtrips++;
   if(group%4==2&&r) {
     for(int k=0;k<r-1;k++)assert(s[k]==0);
     assert(mul(s[r-1],p.back())==1); // P(0)=1, not necessarily monic.
     leading++;
   }
   for(int j=0;j<r;j++)assert(eval(a,roots[j])==amp[j]);
   for(int j=1;j<(int)p.size();j++)for(int b=0;b<12;b++)if(p[j]>>b&1)setbit(q,12*(j-1)+b,lane);
   for(int j=0;j<(int)a.size();j++)for(int b=0;b<12;b++)if(a[j]>>b&1)setbit(q,420+12*j+b,lane);
   int parity=0;
   for(int j=0;j<4095;j++) {
    int mask=group%4==1?4095:group%4==3?0:int(rng()%4096);
    for(int b=0;b<12;b++)if(mask>>b&1)setbit(m,12*j+b,lane);
    auto it=find(roots.begin(),roots.end(),ex[j]);
    if(it!=roots.end())parity^=__builtin_parity(amp[it-roots.begin()]&mask);
   }
   if(parity)phi[lane/64]|=1ull<<(lane%64);
  }
  L seed=2026113012ull+group;
  f.write((char*)&n,4);f.write((char*)&seed,8);
  f.write((char*)q.data(),q.size()*64);f.write((char*)m.data(),m.size()*64);
  f.write((char*)q.data(),q.size()*64);f.write((char*)&phi,64);
 }
 assert(f);cout<<"{\"scope\":\"classical chart plus quotient-coordinate phase fixtures; not coherent syndrome input\",\"roundtrips\":"<<roundtrips<<",\"maximal_leading_zero_cases\":"<<leading<<",\"groups\":[\"ordinary\",\"dense_mask\",\"N_equals_1_cancellation\",\"zero_mask\"],\"group_shots\":512,\"errors\":0}\n";
}
