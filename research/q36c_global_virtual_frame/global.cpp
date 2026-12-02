// SPDX-License-Identifier: Apache-2.0
// Whole-tape virtual permutation, complement transport and exact inverse/fusion.
// Compile against the pinned #551 KMB parser/writer; no input-distribution assumptions.
#define main previous_rank_main
#include "rank.cpp"
#undef main
#include <bitset>
#include <numeric>
struct Hit {
 u64 i; int kind,n; u32 t; array<u32,3> v; array<bool,3> flips;
};
struct Global {
 Kmb& k; Opt out;
 vector<u32> label,phys;
 vector<u64> wr,rd,hard;
 vector<bool> flip;
 vector<Hit> hits;
 unordered_map<u64,size_t> exact,shared;
 set<u64> used;
 u64 pair_count=0,fuse_count=0,ccx_saved=0,ccz_saved=0,hot_saved=0,swaps=0;
 int depth=0;
 Global(Kmb& tape):k(tape),out(tape,false,64),label(k.nq),phys(k.nq),wr(k.nq),rd(k.nq),hard(k.nq),flip(k.nq) {
   iota(label.begin(),label.end(),0);iota(phys.begin(),phys.end(),0);
 }
 u64 exactkey(const Hit& h) {
   u64 a=h.kind==OP_CCX?1:2;
   for(int j=0;j<h.n;j++)a=(a<<10)|h.v[j];
   return (a<<10)|h.t;
 }
 vector<u64> groupkeys(const Hit&h) {
   vector<u64> r;
   if(h.kind==OP_CCX)for(int j=0;j<2;j++)r.push_back((1ull<<30)|(u64(h.t)<<10)|h.v[j]);
   else for(int j=0;j<3;j++)for(int l=j+1;l<3;l++)r.push_back((2ull<<30)|(u64(h.v[j])<<10)|h.v[l]);
   return r;
 }
 bool valid(const Hit& a,const Hit& b) {
   if(a.kind!=b.kind||a.t!=b.t||used.count(a.i))return false;
   // Indices are one-based, so zero denotes no previous event.
   for(int j=0;j<a.n;j++)if(wr[a.v[j]]>a.i)return false;
   if(a.kind==OP_CCX&&(rd[a.t]>a.i||hard[a.t]>a.i))return false;
   return true;
 }
 void lower(vector<KOp>&r,const Hit&a){
   // (x+f)(y+g)... minus its top-degree product.
   for(int mask=0;mask<(1<<a.n)-1;mask++){
     bool on=true;vector<u32> ws;
     for(int j=0;j<a.n;j++)if(mask>>j&1)ws.push_back(phys[a.v[j]]);
       else on=on&&(a.flips[j]!=flip[a.v[j]]);
     if(!on)continue;
     if(a.kind==OP_CCX){
       assert(ws.size()<=1);
       if(ws.empty())r.push_back(plain(OP_X,phys[a.t]));
       else r.push_back(plain(OP_CX,ws[0],phys[a.t]));
     }else{
       assert(ws.size()<=2);
       if(ws.empty())r.push_back(plain(OP_NEG));
       else if(ws.size()==1)r.push_back(plain(OP_Z,ws[0]));
       else r.push_back(plain(OP_CZ,ws[0],ws[1]));
     }
   }
 }
 bool rewrite(const Hit&a,const Hit&b,const KOp&current){
   if(!valid(a,b))return false;
   bool equal=a.v==b.v;
   vector<u32> av(a.v.begin(),a.v.begin()+a.n),bv(b.v.begin(),b.v.begin()+b.n),left,right;
   set_difference(av.begin(),av.end(),bv.begin(),bv.end(),back_inserter(left));
   set_difference(bv.begin(),bv.end(),av.begin(),av.end(),back_inserter(right));
   if(!equal&&(left.size()!=1||right.size()!=1))return false;
   vector<KOp> replacement;lower(replacement,a);
   if(!equal){
     auto cx=plain(OP_CX,phys[left[0]],phys[right[0]]);
     replacement.push_back(cx);replacement.push_back(current);replacement.push_back(cx);
   }
   assert(!out.patches.count(a.i-1)&&!out.patches.count(b.i-1));
   out.patches[a.i-1]={};out.patches[b.i-1]=replacement;
   used.insert(a.i);used.insert(b.i);
   u64 gain=equal?2:1;
   if(equal)pair_count++;else fuse_count++;
   if(b.kind==OP_CCX)ccx_saved+=gain;else ccz_saved+=gain;
   if(a.i>=90000000&&b.i<=98000000)hot_saved+=gain;
   cout<<"VIRTUAL_FRAME_PATCH "<<a.i-1<<" "<<b.i-1<<" kind "<<b.kind<<" paid "<<gain<<" mode "<<(equal?"inverse":"shared")<<" span "<<b.i-a.i<<" emitted "<<replacement.size()<<"\n";
   return true;
 }
 void scan(){
   KDec d(k);KOp o;
   while(d.next(o)){
     const u64 i=d.i;const int op=o.base;
     if(op==OP_POP){if(o.hascond)depth++;else {assert(depth>0);depth--;}continue;}
     bool unconditional=depth==0&&!o.hascond;
     array<u32,3> v{};
     for(int j=0;j<o.nq;j++){assert(o.q[j]<k.nq);v[j]=label[o.q[j]];}
     if(op==OP_SWAP&&unconditional){
       swap(label[o.q[0]],label[o.q[1]]);
       phys[v[0]]=o.q[1];phys[v[1]]=o.q[0];swaps++;continue;
     }
     if(unconditional&&(op==OP_CCX||op==OP_CCZ)){
       Hit h{};h.i=i;h.kind=op;h.n=op==OP_CCX?2:3;h.t=op==OP_CCX?v[2]:0;
       for(int j=0;j<h.n;j++)h.v[j]=v[j];
       sort(h.v.begin(),h.v.begin()+h.n);
       for(int j=0;j<h.n;j++)h.flips[j]=flip[h.v[j]];
       bool ok=false;
       auto e=exact.find(exactkey(h));
       if(e!=exact.end())ok=rewrite(hits[e->second],h,o);
       if(!ok)for(u64 key:groupkeys(h)){
         auto it=shared.find(key);
         if(it!=shared.end()&&rewrite(hits[it->second],h,o)){ok=true;break;}
       }
       if(!ok){
         size_t j=hits.size();hits.push_back(h);exact[exactkey(h)]=j;
         for(u64 key:groupkeys(h))shared[key]=j;
       }
     }
     // Overapproximate every original operation footprint. The emitted
     // replacements never introduce a new dependency across an admitted
     // interval; their extra control is exactly the old stable control.
     // For a shared fusion, the temporary CX changes an extra control.
     // Invalidate pending candidates spanning this new footprint below.
     switch(op){
       case OP_NEG:case OP_BS0:case OP_BS1:case OP_BINV:break;
       case OP_Z:case OP_CZ:case OP_CCZ:
         for(int j=0;j<o.nq;j++)rd[v[j]]=i;break;
       case OP_X:
         if(unconditional)flip[v[0]]=!flip[v[0]];else wr[v[0]]=i;
         break;
       case OP_CX:rd[v[0]]=i;wr[v[1]]=i;break;
       case OP_CCX:rd[v[0]]=rd[v[1]]=i;wr[v[2]]=i;break;
       case OP_SWAP:case OP_CSWAP:
         for(int j=0;j<o.nq;j++)rd[v[j]]=i;
         for(int j=op==OP_CSWAP?1:0;j<o.nq;j++)wr[v[j]]=hard[v[j]]=i;
         break;
       case OP_R:case OP_HMR:rd[v[0]]=wr[v[0]]=hard[v[0]]=i;break;
       default:abort();
     }
     // A completed shared fusion can temporarily access the older extra
     // control at this cut. Conservatively forbid ALL pending pairs from
     // crossing any completed rewrite. This is stronger than necessary,
     // but avoids overlapping-interval composition assumptions entirely.
     if(used.count(i)){
       exact.clear();shared.clear();hits.clear();
     }
   }
   assert(depth==0);
   cout<<"VIRTUAL_FRAME_TOTAL swaps "<<swaps<<" inverse_pairs "<<pair_count<<" fused_pairs "<<fuse_count
       <<" CCX_saved "<<ccx_saved<<" CCZ_saved "<<ccz_saved<<" hot_saved "<<hot_saved
       <<" unconditional_paid_saved "<<ccx_saved+ccz_saved<<"\n"<<flush;
 }
 void save(const char* dst,const char* map){
   ofstream m(map,ios::binary);assert(m);
   KDec d(k);KOp o;while(d.next(o))if(o.base==OP_HMR){u64 i=d.i-1;m.write((char*)&i,8);}
   assert(m.good());m.close();out.write(dst);
 }
};
int main(int n,char**v){assert(n==4);Kmb k;k.load(v[1]);assert(k.nq==900);Global g(k);g.scan();g.save(v[2],v[3]);}
