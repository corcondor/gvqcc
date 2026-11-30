
#include "vendor/native.hpp"
struct W{vector<unsigned char>ops;array<vector<U>,10>a;Reader&r;U B;
W(Reader&rr):r(rr),B(rr.B+16){}
void put(Gate g){ops.push_back(g.op);int m=(g.op&48)>>4;if(m==3){a[2].push_back(g.a);a[3].push_back(g.b);a[4].push_back(g.t);}else if(m==2){a[5].push_back(g.a);a[6].push_back(g.b);}else if(m==1)a[7].push_back(g.a);if((g.op&64)&&(g.op&127)!=6&&(g.op&127)!=7)a[8].push_back(g.bit);if(g.op&128)a[9].push_back(g.cond);}
void flush(){L len=104;for(auto p:r.regs)len+=16+p.len;len+=11*16+ops.size()+8;for(int j=2;j<=9;j++)len+=4*a[j].size();cout.write((char*)&len,8);cout.write(r.data,16);U h[4]={2,r.Q,B,r.Nreg};cout.write((char*)h,16);L c[9]={ops.size(),a[2].size(),a[5].size(),a[7].size(),a[8].size(),a[9].size(),0,0,0};cout.write((char*)c,72);
auto pkt=[&](L t,const char*d,L n){cout.write((char*)&t,8);cout.write((char*)&n,8);if(n)cout.write(d,n);};for(auto p:r.regs)pkt(0,p.ptr,p.len);pkt(1,(char*)ops.data(),ops.size());for(int j=2;j<=9;j++)pkt(j,(char*)a[j].data(),4*a[j].size());pkt(10,nullptr,0);L zero=0;pkt(11,(char*)&zero,8);cout.flush();assert(cout.good());ops.clear();for(auto&v:a)v.clear();}
};
struct NativePatch{L start,end;vector<Gate>old,nw;};
vector<NativePatch>coupling(){vector<NativePatch>v;auto path=getenv("GVQCC_NATIVE_PATCHES");if(!path||!*path)return v;
 ifstream f(path,ios::binary);assert(f);char magic[8];f.read(magic,8);assert(string(magic,8)=="NQCP0001");U np;f.read((char*)&np,4);
 auto gate=[&](){char a[21];f.read(a,21);assert(f);Gate g;g.op=(unsigned char)a[0];memcpy(&g.a,a+1,4);memcpy(&g.b,a+5,4);memcpy(&g.t,a+9,4);memcpy(&g.bit,a+13,4);memcpy(&g.cond,a+17,4);return g;};
 for(U j=0;j<np;j++){NativePatch p;L no,nn;f.read((char*)&p.start,8);f.read((char*)&p.end,8);f.read((char*)&no,8);f.read((char*)&nn,8);assert(no==p.end-p.start);for(L k=0;k<no;k++)p.old.push_back(gate());for(L k=0;k<nn;k++)p.nw.push_back(gate());v.push_back(move(p));}assert(f.peek()==EOF);return v;}
int main(int argc,char**argv){assert(argc==3);Reader r(argv[1]);W w(r);L chunk=stoull(argv[2]),nextCut=chunk;vector<U>stack;L pieces=0,paid=0,hmr=0;auto patches=coupling();size_t pj=0;
auto account=[&](Gate g){if((g.op&48)==48)paid++;if((g.op&127)==80)hmr++;};
for(L i=0;i<r.counts[0];i++){auto g=r.read(i);account(g);int op=g.op&127;
if(pj<patches.size()&&i==patches[pj].start){auto&p=patches[pj];for(size_t j=0;j<p.old.size();j++){auto h=j?r.read(i+j):g;if(j)account(h);auto e=p.old[j];assert(h.op==80&&h.op==e.op&&h.a==e.a&&h.bit==e.bit&&h.cond==e.cond);}for(auto h:p.nw){assert((h.op&48)!=48);w.put(h);}i=p.end-1;pj++;}
else if(g.op==129){assert(stack.size()<16);U b=r.B+stack.size();w.put({64,0,0,0,b,0});w.put({194,0,0,0,b,g.cond});stack.push_back(b);w.put({129,0,0,0,0,b});}
else if(op==1){assert(!stack.empty());U b=stack.back();stack.pop_back();w.put(g);w.put({64,0,0,0,b,0});}else w.put(g);
if(i+1>=nextCut||i+1==r.counts[0]){nextCut=((i+1)/chunk+1)*chunk;for(size_t j=0;j<stack.size();j++)w.put({1});w.put({17,r.Q-1});w.put({17,r.Q-1});w.put({66,0,0,0,r.B+15});w.put({66,0,0,0,r.B+15});w.flush();pieces++;
if(i+1<r.counts[0])for(U b:stack)w.put({129,0,0,0,0,b});}}
assert(stack.empty()&&pj==patches.size());L zero=0;cout.write((char*)&zero,8);cerr<<"pieces "<<pieces<<" source_paid "<<paid<<" source_hmr "<<hmr<<" measurement_frames "<<pj<<"\n";}
