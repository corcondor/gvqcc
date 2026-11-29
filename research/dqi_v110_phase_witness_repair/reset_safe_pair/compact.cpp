#include "affine.hpp"
// No HMR or scope gate is deleted: measurement order and branch snapshots remain.
struct Reverse {
 Reader&r;array<L,12> p{};Reverse(Reader&x):r(x){for(int t=2;t<=9;t++)p[t]=r.P[t].len/4;}
 U get(int i){assert(p[i]);U x;memcpy(&x,r.P[i].ptr+4*--p[i],4);return x;}
 Gate read(L i){Gate g;g.op=(unsigned char)r.P[1].ptr[i];int n=(g.op&48)>>4,t=g.op&127;if(n==3){g.a=get(2);g.b=get(3);g.t=get(4);}else if(n==2){g.a=get(5);g.b=get(6);}else if(n==1)g.a=get(7);if((g.op&64)&&t!=6&&t!=7)g.bit=get(8);if(g.op&128)g.cond=get(9);return g;}
};
struct Live {
 vector<uint8_t> live;vector<U> mark;struct Undo{U id,stamp;uint8_t old;};vector<Undo> log;vector<size_t> frames;
 Live(U B):live(B,1),mark(B){frames.push_back(0);}
 void set(U id,bool x){assert(id<live.size());if(live[id]==x)return;U d=frames.size()-1;if(d&&mark[id]!=d){log.push_back({id,mark[id],live[id]});mark[id]=d;}live[id]=x;}
 void open(){frames.push_back(log.size());}
 void close(){assert(frames.size()>1);size_t b=frames.back();vector<U> added;while(log.size()>b){auto a=log.back();log.pop_back();if(live[a.id]&&!a.old)added.push_back(a.id);live[a.id]=a.old;mark[a.id]=a.stamp;}frames.pop_back();for(U i:added)set(i,1);}
 bool keep(Gate g){int t=g.op&127;bool ci=g.op&128;U c=g.cond&0x7fffffff;if(g.op==1){open();return true;}if(g.op==129){close();set(c,1);return true;}
 if(t==64||t==65||t==66){if(!live[g.bit])return false;if(ci)set(c,1);if(!ci&&t!=66)set(g.bit,0);return true;}
 if(t==80&&!ci)set(g.bit,0);if(ci)set(c,1);return true;}
};
struct Change{L i;Gate g;optional<Gate> tail;};
Gate gone(){Gate g;g.op=255;return g;}
struct Plan{vector<Change> forward;vector<L> backward;L count[256]={},old[256]={},droppedForward=0,dead=0;};
Plan plan(Reader&r,bool pairs){Plan p;Optimizer o(r);o.f.pairs=pairs;for(L i=0;i<r.counts[0];i++){auto g=r.read(i);p.old[g.op]++;auto h=o.step(g);if(!h){p.forward.push_back({i,gone()});p.droppedForward++;}else if(!(*h==g)||o.f.tail)p.forward.push_back({i,*h,o.f.tail});}assert(o.a.f.size()==1&&o.f.f.size()==1);cerr<<"exact product witnesses CCX "<<o.f.reused_ccx<<" CCZ "<<o.f.reused_ccz<<'\n';cerr<<"exact parity CCX "<<o.f.pair_ccx<<" CCZ "<<o.f.pair_ccz<<'\n';cerr<<"forward changes "<<p.forward.size()<<" dropped "<<p.droppedForward<<'\n';
 Reverse rv(r);Live l(r.B);size_t j=p.forward.size();for(L i=r.counts[0];i-->0;){Gate g=rv.read(i);if(j&&p.forward[j-1].i==i){auto &c=p.forward[--j];g=c.g;if(g.op==255)continue;if(c.tail){assert(l.keep(*c.tail));p.count[c.tail->op]++;}}if(!l.keep(g)){p.backward.push_back(i);p.dead++;}else p.count[g.op]++;}assert(!j&&l.frames.size()==1);for(int k=2;k<=9;k++)assert(!rv.p[k]);reverse(p.backward.begin(),p.backward.end());return p;}
struct E{L pos;U del;U v;bool add;};
struct Pack{array<vector<E>,10> e;array<L,10> n{};};
array<optional<U>,10> cols(Gate g){array<optional<U>,10>a{};if(g.op==255)return a;a[1]=g.op;int n=(g.op&48)>>4,t=g.op&127;if(n==3){a[2]=g.a;a[3]=g.b;a[4]=g.t;}else if(n==2){a[5]=g.a;a[6]=g.b;}else if(n==1)a[7]=g.a;if((g.op&64)&&t!=6&&t!=7)a[8]=g.bit;if(g.op&128)a[9]=g.cond;return a;}
Pack edits(Reader&r,Plan const&p){Pack x;r.reset();size_t j=0,k=0;for(L i=0;i<r.counts[0];i++){array<L,12> prev;copy_n(r.idx,12,prev.begin());prev[1]=i;auto g=r.read(i);bool f=j<p.forward.size()&&p.forward[j].i==i,b=k<p.backward.size()&&p.backward[k]==i;if(!f&&!b)continue;const Change*chg=f?&p.forward[j++]:nullptr;Gate h=f?chg->g:g;if(b){k++;h=gone();}auto a=cols(g),z=cols(h),w=cols(!b&&chg&&chg->tail?*chg->tail:gone());for(int t=1;t<=9;t++){
 if(a[t]!=z[t]) x.e[t].push_back({prev[t],U(a[t].has_value()),z[t].value_or(0),z[t].has_value()});
 if(w[t]) x.e[t].push_back({prev[t]+U(a[t].has_value()),0,*w[t],true});
 }}assert(j==p.forward.size()&&k==p.backward.size());return x;}
void emit(Reader&r,Plan const&p){auto x=edits(r,p);auto wr=[](const void*p,size_t n){if(n&&fwrite(p,1,n,stdout)!=n)throw runtime_error("write failed");};auto u64=[&](L v){wr(&v,8);};auto packet=[&](L t,const char*p,L n){u64(t);u64(n);wr(p,n);};L count[9];copy_n(r.counts,9,count);int section[]={1,2,5,7,8,9};for(int k=0;k<6;k++){int t=section[k];L sz=t==1?1:4;count[k]=r.P[t].len/sz;for(auto e:x.e[t])count[k]=count[k]-e.del+e.add;}
 wr(r.data,32);wr(count,72);for(auto v:r.regs)packet(0,v.ptr,v.len);for(int t=1;t<=9;t++){L sz=t==1?1:4,n=r.P[t].len;for(auto e:x.e[t])n=n-e.del*sz+e.add*sz;u64(t);u64(n);L at=0;for(auto e:x.e[t]){L b=e.pos*sz;assert(b>=at&&b+e.del*sz<=r.P[t].len);wr(r.P[t].ptr+at,b-at);if(e.add)wr(&e.v,sz);at=b+e.del*sz;}wr(r.P[t].ptr+at,r.P[t].len-at);}for(int t=10;t<=11;t++)packet(t,r.P[t].ptr,r.P[t].len);if(fflush(stdout))throw runtime_error("flush failed");}
int main(int argc,char**argv){if(argc<2||argc>3)return 2;Reader r(argv[1]);auto p=plan(r,getenv("GVQCC_SINGLE_ONLY")==nullptr);L total=0,paid=0;for(int i=0;i<256;i++){total+=p.count[i];if((i&48)==48)paid+=p.count[i];if(p.old[i]!=p.count[i])cerr<<"op "<<i<<" "<<p.old[i]<<" -> "<<p.count[i]<<'\n';}cerr<<"Q "<<r.Q<<" ops "<<r.counts[0]<<" -> "<<total<<" paid "<<r.counts[1]<<" -> "<<paid<<" forward deletions "<<p.droppedForward<<" dead stores "<<p.dead<<'\n';if(argc==3){assert(string(argv[2])=="--emit");emit(r,p);}return 0;}
