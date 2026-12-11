// SPDX-License-Identifier: Apache-2.0
// Reuse a product without allocating a new qubit or adding an HMR.
// The future destination receives the producer's difference directly.
// Only touch-free intervals with unchanged controls and identical active guard
// scopes are selected. All replacements are exact for arbitrary dirty values.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>
#include <unordered_map>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
using namespace std;
using U=uint32_t;using L=uint64_t;
struct G{uint8_t op=0;U a=0,b=0,c=0,m=0,k=0;};
struct Tape {
 int fd;size_t size;uint8_t *p;U Q,B,R;array<L,9>d{};L start,tail;
 array<uint8_t*,12>col{};array<L,12>len{};
 template<class T>T at(L i){T x;assert(i+sizeof(T)<=size);memcpy(&x,p+i,sizeof(T));return x;}
 Tape(const char*path){fd=open(path,O_RDONLY);assert(fd>=0);struct stat st;int rc=fstat(fd,&st);assert(rc==0);size=st.st_size;
 p=(uint8_t*)mmap(nullptr,size,PROT_READ,MAP_PRIVATE,fd,0);assert(p!=MAP_FAILED);assert(at<U>(16)==2);
 Q=at<U>(20);B=at<U>(24);R=at<U>(28);assert(Q==889);
 for(int j=0;j<9;j++)d[j]=at<L>(32+8*j);
 L i=104;for(U j=0;j<R;j++){assert(at<L>(i)==0);i+=16+at<L>(i+8);}start=i;
 for(int k=1;k<=9;k++){assert(at<L>(i)==(L)k);len[k]=at<L>(i+8);col[k]=p+i+16;i+=16+len[k];assert(i<=size);}
 tail=i;assert(at<L>(i)==10&&at<L>(i+8)==0&&at<L>(i+16)==11&&at<L>(i+24)==8&&at<L>(i+32)==0&&i+40==size);
 assert(d[6]==0&&d[7]==0&&d[8]==0&&len[1]==d[0]);
 }
 ~Tape(){munmap(p,size);close(fd);}
 U w(int j,L i){U v;assert(i*4<len[j]);memcpy(&v,col[j]+4*i,4);return v;}
 struct Iter{L pc=0,i3=0,i2=0,i1=0,im=0,ik=0;};
 G next(Iter &i){G g;g.op=col[1][i.pc++];switch((g.op>>4)&3){case 3:g.a=w(2,i.i3);g.b=w(3,i.i3);g.c=w(4,i.i3++);break;
 case 2:g.a=w(5,i.i2);g.b=w(6,i.i2++);break;case 1:g.a=w(7,i.i1++);break;}
 if(g.op&64)g.m=w(8,i.im++);if(g.op&128)g.k=w(9,i.ik++);return g;}
};
struct Key {U a,b;L x,y,scope;bool operator==(Key const&)const=default;};
struct Hash {size_t operator()(Key const& k)const{return k.x*0x9e3779b97f4a7c15ull^(k.y*0xbf58476d1ce4e5b9ull)^(L(k.a)<<12)^L(k.b)^k.scope;}};
struct Producer {L pc;U t;};
struct Edits{vector<G>pre,post;bool del=false;};
int main(int argc,char**argv){
 if(argc!=4)return 2;Tape t(argv[1]);vector<L>version(t.Q),touch(t.Q),ctouch(t.B);
 vector<L> scopes;L scope=0,seq=0;
 unordered_map<Key,vector<Producer>,Hash> cache;cache.reserve(400000);
 map<L,Edits> edit;
 vector<L> reserved(t.Q);
 L fanout=0,phase=0,cancel=0,paidOld=0,closedThrough=0;
 ofstream audit(argv[3]);audit<<"producer,consumer,source,target,kind\n";
 Tape::Iter it;
 for(L pc=0;pc<t.d[0];pc++){
 G g=t.next(it);const U op=g.op&127;const bool cond=g.op&128;
 if(g.op==129){scopes.push_back(scope);scope=++seq;continue;}
 if(g.op==1){assert(!scopes.empty());scope=scopes.back();scopes.pop_back();continue;}
 // Cache key includes versioned controls, not gate indices or sampled values.
 auto key=[&](U a,U b){if(a>b)swap(a,b);return Key{a,b,version[a],version[b],scope};};
 bool deleted=false;
 // Classical conditional product operations are not transformed.
 if(op==49&&!cond){
 ++paidOld;Key k=key(g.a,g.b);auto z=cache.find(k);
 if(z!=cache.end())for(auto p=z->second.rbegin();p!=z->second.rend();++p){
   if(pc-p->pc>1000000)break;
   // Future target may be arbitrary dirty, but must not be read or changed
   // before this consumer. A zero spare is not needed.
   if(p->pc<closedThrough||touch[g.c]>p->pc+(p->t==g.c)||reserved[g.c]>p->pc||edit[p->pc].del)continue;
   if(p->t==g.c){
     // Same-target cancellation: don't cancel a producer already fanned out.
     if(!edit[p->pc].pre.empty()||!edit[p->pc].post.empty())continue;
     edit[p->pc].del=true;edit[pc].del=true;++cancel;
   }else{
     G cx{33,p->t,g.c};edit[p->pc].pre.push_back(cx);edit[p->pc].post.push_back(cx);
     edit[pc].del=true;++fanout;
   }
   closedThrough=pc+1;reserved[g.c]=pc+1;deleted=true;audit<<p->pc<<','<<pc<<','<<p->t<<','<<g.c<<','<<(p->t==g.c?"cancel":"dirty_fanout")<<'\n';break;
 }
 // Retain actual paid producers only.
 if(!deleted){auto&v=cache[k];if(v.size()>=8)v.erase(v.begin());v.push_back({pc,g.c});}
 }else if(op==48&&!cond){
 ++paidOld;
 for(int rot=0;rot<3&&!deleted;rot++){
 U a=rot==0?g.a:rot==1?g.a:g.b,b=rot==0?g.b:g.c,c=rot==0?g.c:rot==1?g.b:g.a;
 auto z=cache.find(key(a,b));if(z==cache.end())continue;
 for(auto p=z->second.rbegin();p!=z->second.rend();++p){
   if(pc-p->pc>1000000)break;
   if(p->pc<closedThrough||p->t==c||version[c]>p->pc||reserved[c]>p->pc||edit[p->pc].del)continue;
   G cz{32,p->t,c};edit[p->pc].pre.push_back(cz);edit[p->pc].post.push_back(cz);edit[pc].del=true;closedThrough=pc+1;deleted=true;++phase;
   audit<<p->pc<<','<<pc<<','<<p->t<<','<<c<<",phase_fanout\n";break;
 }
 }
 }else if((g.op&48)==48)++paidOld;
 // Mark all original quantum reads and writes, including diagonal gates.
 // Nested scope boundaries invalidate control values through physical writes;
 // matched products are always in the exact same scope instance.
 if((g.op&48)>=16)touch[g.a]=pc+1;if((g.op&48)>=32)touch[g.b]=pc+1;if((g.op&48)==48)touch[g.c]=pc+1;
 if(op==49)version[g.c]=pc+1;
 else if(op==50){version[g.b]=version[g.c]=pc+1;}
 else if(op==33)version[g.b]=pc+1;
 else if(op==34){version[g.a]=version[g.b]=pc+1;}
 else if(op==17||op==18||op==80)version[g.a]=pc+1;
 else if((g.op&48)&&op!=16&&op!=32&&op!=48){
   // No unmodeled quantum operation may be crossed by a selected match.
   fill(version.begin(),version.end(),pc+1);fill(touch.begin(),touch.end(),pc+1);cache.clear();
 }
 if(pc%2000000==0)cerr<<"pc "<<pc<<" fanout "<<fanout<<" phase "<<phase<<" cancel "<<cancel<<"\n";
 }
 assert(scopes.empty()&&paidOld==t.d[1]);
 vector<uint8_t>ops;ops.reserve(t.d[0]+fanout*2+phase*2);
 array<vector<U>,10>p;
 for(int j=2;j<10;j++)p[j].reserve(t.len[j]/4+(j==5||j==6?fanout*2+phase*2:0));
 auto emit=[&](G g){ops.push_back(g.op);switch((g.op>>4)&3){case 3:p[2].push_back(g.a);p[3].push_back(g.b);p[4].push_back(g.c);break;case 2:p[5].push_back(g.a);p[6].push_back(g.b);break;case 1:p[7].push_back(g.a);break;}
 if(g.op&64)p[8].push_back(g.m);if(g.op&128)p[9].push_back(g.k);};
 Tape::Iter rd;auto e=edit.begin();
 for(L pc=0;pc<t.d[0];pc++){
 G g=t.next(rd);
 if(e!=edit.end()&&e->first==pc){for(G x:e->second.pre)emit(x);if(!e->second.del)emit(g);for(G x:e->second.post)emit(x);++e;}else emit(g);
 }
 L saved=fanout+phase+2*cancel;assert(p[2].size()+saved==t.d[1]);assert(p[8].size()==t.d[4]&&p[9].size()==t.d[5]);
 array<L,9>d={ops.size(),p[2].size(),p[5].size(),p[7].size(),p[8].size(),p[9].size(),0,0,0};
 vector<uint8_t>head(t.p,t.p+t.start);memcpy(head.data()+32,d.data(),72);
 ofstream f(argv[2],ios::binary);auto scalar=[&](L v){f.write((char*)&v,8);};f.write((char*)head.data(),head.size());
 scalar(1);scalar(ops.size());f.write((char*)ops.data(),ops.size());
 for(int k=2;k<=9;k++){scalar(k);scalar(p[k].size()*4);f.write((char*)p[k].data(),p[k].size()*4);}f.write((char*)t.p+t.tail,t.size-t.tail);f.close();assert(f);
 cout<<"{\"width\":"<<t.Q<<",\"old_ops\":"<<t.d[0]<<",\"new_ops\":"<<d[0]<<",\"old_static_paid\":"<<t.d[1]<<",\"new_static_paid\":"<<d[1]<<",\"dirty_fanouts\":"<<fanout<<",\"phase_fanouts\":"<<phase<<",\"cancel_pairs\":"<<cancel<<"}\n";
}
