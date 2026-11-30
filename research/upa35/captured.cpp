// Convert saved syndrome fixtures CLASSICALLY for component regression only.
#define main upstream_main
#include "upstream/unified.cpp"
#undef main
int main(int argc,char**argv){
 init();assert(argc==3);string input=argv[1];ofstream out(argv[2],ios::binary);assert(out);
 U groups=4,nq=W,nb=B;out.write((char*)&groups,4);out.write((char*)&nq,4);out.write((char*)&nb,4);
 int count=0;
 for(string name:{"panel0.bin","batch165_panel.bin","panel4.bin","zero_panel.bin"}) {
  ifstream f(input+"/"+name,ios::binary);assert(f);U one,kind,n;L seed;
  f.read((char*)&one,4);f.read((char*)&kind,4);f.read((char*)&n,4);f.read((char*)&seed,8);
  assert(one==1&&n<=512);vector<V>s(W),m(B),q(W);V phi;
  f.read((char*)s.data(),W*64);f.read((char*)m.data(),M*64);f.read((char*)&phi,64);assert(f&&f.peek()==EOF);
  for(U lane=0;lane<n;lane++) {
   auto bit=[&](const V&v){return int((v[lane/64]>>(lane%64))&1);};P syndrome(70);
   for(int j=0;j<70;j++)for(int b=0;b<12;b++)syndrome[j]|=bit(s[j*12+b])<<b;
   auto [p,a]=chart(syndrome);assert(restore(p,a)==syndrome);
   for(int j=1;j<(int)p.size();j++)for(int b=0;b<12;b++)if(p[j]>>b&1)setbit(q,12*(j-1)+b,lane);
   for(int j=0;j<(int)a.size();j++)for(int b=0;b<12;b++)if(a[j]>>b&1)setbit(q,420+12*j+b,lane);
   int parity=0;
   for(int j=0;j<4095;j++)if(eval(p,ex[j])==0) {
    int mask=0;for(int b=0;b<12;b++)mask|=bit(m[12*j+b])<<b;
    parity^=__builtin_parity(eval(a,ex[j])&mask);
   }
   assert(parity==bit(phi));count++;
  }
  out.write((char*)&n,4);out.write((char*)&seed,8);out.write((char*)q.data(),W*64);
  out.write((char*)m.data(),B*64);out.write((char*)q.data(),W*64);out.write((char*)&phi,64);
 }
 assert(out);cout<<"{\"scope\":\"saved syndromes CLASSICALLY converted to PA; not a quantum decoder\",\"shots\":"<<count<<",\"syndrome_roundtrip_errors\":0,\"reference_phase_errors\":0}\n";
}
