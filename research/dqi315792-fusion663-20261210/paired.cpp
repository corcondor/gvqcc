
#include "kmb.hpp"
#include <bits/stdc++.h>
using namespace std;
using W=uint64_t;
static W rng(W &s){s+=0x9e3779b97f4a7c15ULL;W z=s;z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}
struct Sim {
 vector<W> q,b; W phase=0,paid=0,hmr=0,reset=0,seed=0;
 Sim(size_t Q,size_t B,W s):q(Q),b(B),seed(s){}
 W get(I c){I v=c&0x7fffffff;assert(v<b.size());return b[v]^(c>>31?~W(0):0);}
 void run(string path){
 KMB k(path.c_str());assert(k.Q<=q.size()&&k.B<=b.size());vector<W> stack{~W(0)};stack.reserve(20);
 for(U i=0;i<k.N;i++){
 Op o=k.next(i); int op=o.code(); W active=stack.back();
 if(op==1){if(o.cond())stack.push_back(active&get(o.c));else{assert(stack.size()>1);stack.pop_back();}continue;}
 if(o.cond())active&=get(o.c);
 // Draw one packed independent random coin for each reset/HMR instruction, even when inactive.
 W v=0;if(op==18||op==80)v=rng(seed);
 if(!active)continue;
 if(o.paid())paid+=__builtin_popcountll(active);
 switch(op){
 case 0: phase^=active;break;
 case 16:phase^=q[o.a]&active;break;
 case 17:q[o.a]^=active;break;
 case 18:phase^=q[o.a]&v&active;q[o.a]&=~active;reset+=__builtin_popcountll(active);break;
 case 32:phase^=q[o.a]&q[o.b]&active;break;
 case 33:q[o.b]^=q[o.a]&active;break;
 case 34:{W x=(q[o.a]^q[o.b])&active;q[o.a]^=x;q[o.b]^=x;break;}
 case 48:phase^=q[o.a]&q[o.b]&q[o.t]&active;break;
 case 49:q[o.t]^=q[o.a]&q[o.b]&active;break;
 case 50:{W x=(q[o.b]^q[o.t])&q[o.a]&active;q[o.b]^=x;q[o.t]^=x;break;}
 case 64:b[o.m]&=~active;break;
 case 65:b[o.m]|=active;break;
 case 66:b[o.m]^=active;break;
 case 80:phase^=q[o.a]&v&active;q[o.a]&=~active;b[o.m]=(b[o.m]&~active)|(v&active);hmr+=__builtin_popcountll(active);break;
 default:cerr<<"unknown "<<op<<" at "<<i<<endl;abort();
 }}
 k.check();assert(stack.size()==1);munmap(k.p,k.size);
 }
};
int main(int argc,char**argv){
 assert(argc==3);string root=argv[1];ifstream f(argv[2],ios::binary);assert(f);I groups;f.read((char*)&groups,4);
 for(I g=0;g<groups;g++){
 W seed,ep; f.read((char*)&seed,8);f.read((char*)&ep,8);
 Sim s(900,1405026,seed);
 f.read((char*)s.q.data(),900*8);f.read((char*)s.b.data(),694204*8);assert(f);
 auto initq=s.q,initb=s.b;
 for(int j=0;j<4;j++)s.run(root+"/projection"+to_string(j)+".kmb");
 s.run(root+"/transform.kmb");
 Sim p=s,c=s;p.run(root+"/parent_ledger_alias.kmb");c.run(root+"/parent_663fusion.kmb");
 p.run(root+"/restore.kmb");c.run(root+"/restore.kmb");
 W pd=0,cd=0,qd=0,bd=0,cb=0, pb=0;
 for(int j=0;j<900;j++){pd|=p.q[j]^initq[j];cd|=c.q[j]^initq[j];qd|=p.q[j]^c.q[j];}
 // first 49140 bits are not assumed public; caller emits exact public IDs below.
 vector<I> pub(49140);f.read((char*)pub.data(),pub.size()*4);assert(f);
 for(auto j:pub){pb|=p.b[j]^initb[j];cb|=c.b[j]^initb[j];bd|=p.b[j]^c.b[j];}
 W pp=p.phase^ep,cp=c.phase^ep;
 cout<<"{\"group\":"<<g<<",\"shots\":64,\"parent_paid\":"<<p.paid<<",\"child_paid\":"<<c.paid<<",\"saved\":"<<p.paid-c.paid<<",\"parent_hmr\":"<<p.hmr<<",\"child_hmr\":"<<c.hmr<<",\"parent_value_error\":"<<__builtin_popcountll(pd)<<",\"child_value_error\":"<<__builtin_popcountll(cd)<<",\"parent_mask_error\":"<<__builtin_popcountll(pb)<<",\"child_mask_error\":"<<__builtin_popcountll(cb)<<",\"parent_phase_error\":"<<__builtin_popcountll(pp)<<",\"child_phase_error\":"<<__builtin_popcountll(cp)<<",\"paired_quantum_diff\":"<<__builtin_popcountll(qd)<<",\"paired_mask_diff\":"<<__builtin_popcountll(bd)<<",\"paired_phase_diff\":"<<__builtin_popcountll(p.phase^c.phase)<<",\"parent_union\":"<<__builtin_popcountll(pd|pb|pp)<<",\"child_union\":"<<__builtin_popcountll(cd|cb|cp)<<"}"<<endl;
 }}
