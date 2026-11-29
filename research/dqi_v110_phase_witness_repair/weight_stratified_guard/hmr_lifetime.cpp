#include "native.hpp"
struct Hit {
 L i;U q,b;
 L qtouch=0,bread=0,bwrite=0,rng=0;
 U oq=0,ob=0;
};
int main(int argc,char**argv){
 if(argc!=2)return 2;
 Reader r(argv[1]);unordered_set<L> requests;{ifstream f("gate_selected.txt");for(L i;f>>i;)requests.insert(i);}
 vector<Hit> a;
 for(L i=0;i<r.counts[0];i++){
   auto g=r.read(i);U k=g.op&127,ar=(g.op>>4)&3;
   for(auto &h:a){
    if(!h.qtouch&&((ar>0&&g.a==h.q)||(ar>1&&g.b==h.q)||(ar>2&&g.t==h.q))){h.qtouch=i;h.oq=g.op;}
    if(!h.bread&&(g.op&128)&&(g.cond&0x7fffffff)==h.b){h.bread=i;h.ob=g.op;}
    if(!h.bwrite&&(g.op&64)&&g.bit==h.b)h.bwrite=i;
    if(!h.rng&&(k==80||k==18))h.rng=i;
   }
   if(k==80&&requests.count(i))a.push_back({i,g.a,g.bit});
 }
 cout<<"[\n";
 for(U j=0;j<a.size();j++){
  auto &h=a[j];if(j)cout<<",\n";
  cout<<"{\"gate\":"<<h.i<<",\"target_q\":"<<h.q<<",\"bit\":"<<h.b
      <<",\"next_q_use\":"<<h.qtouch<<",\"next_q_opcode\":"<<h.oq<<",\"next_classical_read\":"<<h.bread
      <<",\"read_opcode\":"<<h.ob<<",\"next_classical_write\":"<<h.bwrite<<",\"next_rng\":"<<h.rng<<"}";
 }
 cout<<"\n]\n";
}
