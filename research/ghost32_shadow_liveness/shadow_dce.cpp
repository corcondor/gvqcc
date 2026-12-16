#include "native.hpp"
// Exact backwards liveness for the private shadow bank. Preserve all final bits,
// all HMR operations/order, all original/non-shadow writes and all scopes.
constexpr U FIRST=844911, NUM=1743;using Live=bitset<NUM>;
int main(int argc,char**argv){assert(argc==4);Reader r(argv[1]);assert(r.B==FIRST+NUM&&r.Q==900&&r.counts[0]==619145265&&r.counts[1]==317988);L ix[10]={};for(int j=2;j<=9;j++)ix[j]=r.P[j].len/4;Live live;live.set();vector<Live>stack;vector<L>D[10];L dead[3]={};auto popcol=[&](int j){assert(ix[j]);U v;memcpy(&v,r.P[j].ptr+4*--ix[j],4);return v;};auto mark=[&](U q){q&=0x7fffffff;if(q>=FIRST&&q<FIRST+NUM)live.set(q-FIRST);};auto privatebit=[](U b){return FIRST<=b&&b<FIRST+NUM;};
 for(L i=r.counts[0];i-->0;){int code=(unsigned char)r.P[1].ptr[i],op=code&127,n=(code&48)>>4;bool guard=code&128;U cond=guard?popcol(9):0;bool hasbit=(code&64)&&op!=6&&op!=7;U bit=hasbit?popcol(8):0;
  if(n==3){--ix[2];--ix[3];--ix[4];}else if(n==2){--ix[5];--ix[6];}else if(n==1)--ix[7];
  if(code==129){assert(!stack.empty());live|=stack.back();stack.pop_back();mark(cond);continue;}if(op==1){stack.push_back(live);continue;}
  if(op==64||op==65||op==66){if(privatebit(bit)){if(!live.test(bit-FIRST)){D[1].push_back(i);D[8].push_back(ix[8]);if(guard)D[9].push_back(ix[9]);dead[op-64]++;continue;}if(op!=66&&!guard)live.reset(bit-FIRST);}if(guard)mark(cond);continue;}
  if(op==80&&privatebit(bit)&&!guard)live.reset(bit-FIRST);if(guard)mark(cond);
 }
 assert(stack.empty());for(int i=2;i<=9;i++)assert(ix[i]==0);for(auto &v:D){reverse(v.begin(),v.end());assert(adjacent_find(v.begin(),v.end())==v.end());}L c[9];copy(r.counts,r.counts+9,c);c[0]-=D[1].size();c[4]-=D[8].size();c[5]-=D[9].size();cerr<<"ops "<<r.counts[0]<<" -> "<<c[0]<<" removed "<<D[1].size()<<" store0 "<<dead[0]<<" store1 "<<dead[1]<<" flip "<<dead[2]<<" paid "<<c[1]<<"\n";
 ofstream idx(argv[3],ios::binary);L nd=D[1].size();idx.write((char*)&nd,8);idx.write((char*)D[1].data(),nd*8);idx.close();
 ofstream o(argv[2],ios::binary);assert(o);o.write(r.data,32);o.write((char*)c,72);auto pkt=[&](L t,const char*d,L n){o.write((char*)&t,8);o.write((char*)&n,8);if(n)o.write(d,n);};for(auto p:r.regs)pkt(0,p.ptr,p.len);for(L k=1;k<=9;k++){L sz=k==1?1:4,n=r.P[k].len-sz*D[k].size();o.write((char*)&k,8);o.write((char*)&n,8);L old=0;for(L d:D[k]){L p=d*sz;assert(p>=old&&p<r.P[k].len);if(p>old)o.write(r.P[k].ptr+old,p-old);old=p+sz;}if(old<r.P[k].len)o.write(r.P[k].ptr+old,r.P[k].len-old);}for(L k=10;k<=11;k++)pkt(k,r.P[k].ptr,r.P[k].len);assert(o.good());}
