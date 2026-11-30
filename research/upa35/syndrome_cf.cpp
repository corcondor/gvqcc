// Independent formal-series oracle. No part of this output prepares PA inputs.
#define main upstream_main
#include "upstream/unified.cpp"
#undef main
P cf(P f){
 for(int k=0;k<70;k++){
  int a=f[k];if(!a)continue;int ai=inv(a);P g(70-k);g[0]=ai;
  for(int n=1;n<70-k;n++){
   int v=0;for(int i=1;i<=n;i++)v^=mul(f[k+i],g[n-i]);g[n]=mul(v,ai);
  }
  int aa=mul(a,a);for(int n=1;n<70-k;n++)f[k+n]=mul(aa,g[n]);
 }
 return f;
}
pair<P,P> fromcf(const P&a){
 vector<int>pos;for(int j=0;j<70;j++)if(a[j])pos.push_back(j);
 if(pos.empty())return {{1},{}};
 P n{a[pos.back()]},d{1};
 for(int k=int(pos.size())-2;k>=0;k--){
  int v=a[pos[k]],delta=pos[k+1]-pos[k];P nn=d,dd=d,shift(delta);
  for(int&x:nn)x=mul(x,mul(v,v));for(int&x:dd)x=mul(x,v);
  shift.insert(shift.end(),n.begin(),n.end());n=move(nn);d=add(dd,shift);
 }
 n.insert(n.begin(),pos[0],0);int scale=inv(d[0]);
 for(int&x:d)x=mul(x,scale);for(int&x:n)x=mul(x,scale);trim(n);
 // A finite C-fraction need not itself be the [34/35] approximant on
 // singular rank profiles. Interpret its 70-jet using independent Euclid.
 P series(70);
 for(int j=0;j<70;j++){
  int v=j<(int)n.size()?n[j]:0;
  for(int i=1;i<=j&&i<(int)d.size();i++)v^=mul(d[i],series[j-i]);
  series[j]=v;
 }
 P aa(71),bb=series,u{},v{1};aa[70]=1;trim(bb);
 if(bb.empty())return {{1},{}};
 while(bb.size()>35){auto [q,rem]=divmod(aa,bb);P vv=add(u,prod(q,v));aa=move(bb);bb=move(rem);u=move(v);v=move(vv);}
 assert(!v.empty()&&v[0]);scale=inv(v[0]);d=v;n=bb;
 for(int&x:d)x=mul(x,scale);for(int&x:n)x=mul(x,scale);
 int r=d.size()-1;assert(r<=35&&int(n.size())<=r);
 P p=d;reverse(p.begin(),p.end());scale=inv(p[0]);for(int&x:p)x=mul(x,scale);
 P nx(r);for(int j=0;j<r;j++)nx[j]=mul(j<(int)n.size()?n[j]:0,scale);
 reverse(nx.begin(),nx.end());trim(nx);P xp(r+1);
 for(int j=1;j<=r;j+=2)xp[j]=p[j];trim(xp);
 if(!r)return {p,{}};
 return {p,mod(prod(nx,inverse_mod(xp,p)),p)};
}
int main(int argc,char**argv){
 init();assert(argc==3);ofstream out(argv[2],ios::binary);assert(out);
 vector<P> syndromes;mt19937_64 rng(2026113040);
 for(int r=0;r<=35;r++)for(int rep=0;rep<8;rep++){
  vector<int> roots,amp;set<int>used;P p{1};
  for(int j=0;j<r;j++){
   int x;do{x=ex[rng()%4095];}while(!used.insert(x).second);
   roots.push_back(x);p=prod(p,P{1,inv(x)});
  }
  for(int x:roots){
   int e=1+rng()%4095;
   if(rep==0){P der(p.size()-1);for(int j=1;j<(int)p.size();j+=2)der[j-1]=p[j];e=inv(mul(x,eval(der,x)));}
   amp.push_back(e);
  }
  P s(70);for(int j=0;j<r;j++){int v=mul(amp[j],roots[j]);for(int k=0;k<70;k++){s[k]^=v;v=mul(v,roots[j]);}}
  syndromes.push_back(s);
 }
 for(string name:{"panel0.bin","batch165_panel.bin","panel4.bin","zero_panel.bin"}){
  ifstream f(string(argv[1])+"/"+name,ios::binary);assert(f);U one,kind,n;L seed;
  f.read((char*)&one,4);f.read((char*)&kind,4);f.read((char*)&n,4);f.read((char*)&seed,8);
  vector<V>s(840);f.read((char*)s.data(),s.size()*64);assert(f&&one==1);
  for(U lane=0;lane<n;lane++){P v(70);for(int j=0;j<70;j++)for(int b=0;b<12;b++)v[j]|=int(s[12*j+b][lane/64]>>(lane%64)&1)<<b;syndromes.push_back(v);}
 }
 U n=syndromes.size();out.write((char*)&n,4);int comparisons=0;
 for(const P&s:syndromes){
  P a=cf(s);assert(fromcf(a)==chart(s));assert(restore(fromcf(a).first,fromcf(a).second)==s);comparisons++;
  for(int v:s){U x=v;out.write((char*)&x,4);}for(int v:a){U x=v;out.write((char*)&x,4);}
 }
 assert(out);cout<<"{\"syndrome_inputs\":"<<n<<",\"weights\":\"0..35 plus 1312 captured\",\"cf_to_PA_reference_comparisons\":"<<comparisons<<",\"errors\":0}\n";
}
