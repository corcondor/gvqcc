// SPDX-License-Identifier: Apache-2.0
// Hermitian moment code and time-colored cache forest.
#include "native.hpp"
#include <bitset>
constexpr int NC=4026,NR=14,NQ=889,NB=890;
using F=bitset<NB>;
struct Cell{L first,start,end,hmr;U guard,base,mask;int index;vector<int> ids,pivots,starters;};
struct Row{int start,end,anchor,alt; vector<int> vs;};struct Variant{int row,weight;};vector<Row> rows;vector<Variant> variants;
const vector<U> ladder={879,873,888,881,867,875,870,877,878,887};
struct ChartOp{int op,a,b;};vector<ChartOp> chart;vector<U> hosts;vector<Cell> cells;
Gate op(int o,U a=0,U b=0,U t=0,U bit=0,U cond=0){return Gate{(unsigned char)o,a,b,t,bit,cond};}
constexpr int AS=58,AE=121,BS=3962,BE=4025, BLOCKS=62;
void plan(){ifstream f("anchor_plan.txt");int n;f>>n;while(n--){ChartOp x;f>>x.op>>x.a>>x.b;chart.push_back(x);}f>>n;while(n--){U q;f>>q;hosts.push_back(q);}assert(hosts.size()==NR);f>>n;while(n--){Row r;int k;f>>r.start>>r.end>>r.anchor>>r.alt>>k;while(k--){int w;f>>w;r.vs.push_back(variants.size());variants.push_back({(int)rows.size(),w});}rows.push_back(r);}vector<int> actual(variants.size());for(int i=0;i<NC;i++){Cell c{};int n;f>>c.first>>c.guard>>c.base>>n;c.index=i;c.start=c.first-14;for(int j=0;j<(int)rows.size();j++){if(rows[j].start==i)c.starters.push_back(j);if(rows[j].end==i)c.pivots.push_back(j);}while(n--){int j;f>>j;assert(j>=0&&j<(int)variants.size());auto &r=rows[variants[j].row];assert(r.start<=i&&i<=r.end);c.ids.push_back(j);actual[j]++;}assert(f&&c.guard==54973&&c.base%12==0&&c.base+11<852);for(int p:c.pivots)assert(find(c.ids.begin(),c.ids.end(),rows[p].vs[0])!=c.ids.end());cells.push_back(c);}for(int v=0;v<(int)variants.size();v++){assert(actual[v]==variants[v].weight&&actual[v]%2==0);auto r=rows[variants[v].row];if(v==r.vs[0])assert(find(cells[r.start].ids.begin(),cells[r.start].ids.end(),v)!=cells[r.start].ids.end());else assert(find(cells[r.start].ids.begin(),cells[r.start].ids.end(),v)==cells[r.start].ids.end()&&find(cells[r.end].ids.begin(),cells[r.end].ids.end(),v)==cells[r.end].ids.end());}}
// Bit-polynomial certificate for all physical source words. Does not assume any input sampler.
void certify(Reader&r){array<F,NQ> q;for(int i=0;i<NQ;i++)q[i].set(i);vector<array<F,NB>> mat(variants.size()+BLOCKS-1);F one;one.set(NQ);
 const L lo=cells.front().start;vector<int> known(NQ,-1),used(NQ);for(int i=840;i<NQ;i++)known[i]=0;
 int depth=0,cell=0;bool in=false;vector<Gate> tape;L start=0;int nclosed=0;int points=0;int pivots=0;int terms=0;
 for(L i=0;i<r.counts[0];i++){
  Gate g=r.read(i);int o=g.op&127;int ar=(o>>4)&3;bool cond=depth||g.op&128;
  if(i<lo){auto set=[&](U j,int v){if(!cond||known[j]==v)known[j]=v;else known[j]=-1;};auto plus=[&](U j,int v){if(v!=0)set(j,known[j]<0||v<0?-1:known[j]^v);};auto mul=[](int a,int b){return a==0||b==0?0:a==1&&b==1?1:-1;};if(g.op==129)depth++;else if(o==1)depth--;else switch(o){case 17:plus(g.a,1);break;case 18:case 80:set(g.a,0);break;case 33:plus(g.b,known[g.a]);break;case 34:{int a=known[g.a],b=known[g.b];set(g.a,b);set(g.b,a);break;}case 49:plus(g.t,mul(known[g.a],known[g.b]));break;case 50:{int a=known[g.b],b=known[g.t],c=known[g.a];if(c==1){set(g.b,b);set(g.t,a);}else if(c!=0&&a!=b){set(g.b,-1);set(g.t,-1);}break;}default:break;}continue;}
  if(i==lo){assert(depth==0);for(U j:hosts)assert(known[j]==0);for(U j:ladder)assert(known[j]==0);}
  if(cell==NC)break;
  if(ar>=1)used[g.a]++;if(ar>=2)used[g.b]++;if(ar==3)used[g.t]++;
  auto &c=cells[cell];
  if(!in&&i==c.start){assert(depth==0&&g==op(129,0,0,0,0,c.guard));array<F,12> f;for(int k=0;k<12;k++)f[k]=q[c.base+k];for(auto h:chart){if(h.op==33)f[h.b]^=f[h.a];else{assert(h.op==34);swap(f[h.a],f[h.b]);}}for(auto &h:f)h^=one;
   pivots+=c.pivots.size();
   if(!c.ids.empty()||AS<=cell){points++;terms+=5;array<F,NB> v;for(int u=0;u<5;u++)for(int j=0;j<NB;j++)if(f[2*u][j])v[j]^=f[2*u+1];for(int k:c.ids)for(int j=0;j<NB;j++)mat[k][j]^=v[j];if(AS<=cell&&cell<=AE){for(int k=0;k<(int)variants.size();k++)if(rows[variants[k].row].anchor)for(int j=0;j<NB;j++)mat[k][j]^=v[j];}if(AS<=cell){int b=(cell-AS)/64; if(!b){for(int k=0;k<BLOCKS-1;k++)for(int j=0;j<NB;j++)mat[variants.size()+k][j]^=v[j];}else{for(int j=0;j<NB;j++)mat[variants.size()+b-1][j]^=v[j];}}}
   in=true;start=i;tape.clear();
  }
  if(in){tape.push_back(g);if(g.op==129)depth++;else if(o==1)depth--;
   if(depth==0){c.end=i;assert(tape.size()>50&&tape.front()==op(129,0,0,0,0,c.guard)&&tape.back()==op(1));for(int j=0;j<12;j++){assert(tape[1+j]==op(17,c.base+j));assert(tape[tape.size()-13+j]==op(17,c.base+j));}for(int j=0;j<10;j++){assert(tape[13+2*j]==op(18,ladder[j]));Gate want=j==0?op(49,c.base,c.base+1,ladder[0]):op(49,ladder[j-1],c.base+j+1,ladder[j]);assert(tape[14+2*j]==want);}
    size_t t=tape.size()-15;assert((tape[t].op&127)==80&&tape[t].a==ladder[0]);c.hmr=start+t;c.mask=tape[t].bit;assert(tape[t+1]==op(160,c.base,c.base+1,0,0,c.mask));for(int j=0;j<10;j++){size_t z=t-2*j;assert(tape[z]==op(80,ladder[j],0,0,c.mask));Gate v=j==0?op(160,c.base,c.base+1,0,0,c.mask):op(160,ladder[j-1],c.base+j+1,0,0,c.mask);assert(tape[z+1]==v);}
    // Original phase body is data-preserving and does not touch any ladder other than the exact terminal CCZ.
    int nccz=0;for(size_t j=33;j<t-18;j++){auto h=tape[j];int k=h.op&127;auto chk=[&](U x){assert(x<c.base||x>=c.base+12);assert(find(ladder.begin(),ladder.end(),x)==ladder.end());};if(k==48){assert(h.a==ladder[9]&&h.b==c.base+11);assert(find(ladder.begin(),ladder.end(),h.t)==ladder.end());nccz++;}else{assert(k!=49&&k!=50&&k!=80&&k!=18);if(k==17)chk(h.a);if(k==33)chk(h.b);if(k==34){chk(h.a);chk(h.b);}}}assert(nccz==1);in=false;cell++;nclosed++;
   }continue;
  }
  if(g.op==129){depth++;continue;}if(o==1){depth--;continue;}if(ar){assert(depth==0&&!(g.op&128));switch(o){case 17:q[g.a]^=one;break;case 33:q[g.b]^=q[g.a];break;case 34:swap(q[g.a],q[g.b]);break;default:cerr<<"non-affine between cells "<<i<<" op="<<o<<"\n";abort();}}
 }
 assert(nclosed==NC&&pivots==(int)rows.size());for(U j:hosts)assert(used[j]==0);
 for(int k=0;k<(int)mat.size();k++)for(int j=0;j<NB;j++)for(int l=j;l<NB;l++){bool coeff=(j==l)?mat[k][j][j]:(mat[k][j][l]^mat[k][l][j]);if(j<NQ&&l==j)coeff^=mat[k][j][NQ]^mat[k][NQ][j];if(j<NQ&&l==NQ)continue;if(coeff){cerr<<"COEFF FAILURE row "<<k<<" bit "<<j<<","<<l<<endl;abort();}}
 cout<<"PHYSICAL_CERT "<<nclosed<<" cells, "<<points<<" active, "<<terms<<" cache products, "<<variants.size()<<" exact quadratic identities; 61 moving-anchor equalities; "<<NR<<" clean hosts reused by interval coloring\n"<<flush;
}

constexpr U NEG=0x80000000U;
struct Compiler{Writer&w;U cur,z,neg,inserted;vector<U> en,chosen,inactive,selected,baseSelected;U anchorOK,useAnchor,eligible,better,equal,seen;array<U,BLOCKS> blockOK,firstBlock,lastBlock,inside,scatter;array<U,10> count0,count1;vector<array<U,NR>> slot;array<U,NR> busy,source;array<U,4> cnt;U full,replace,take,hasP,hasS,member;array<U,NR> temp;array<array<U,12>,NC> masks;vector<U> eq;vector<vector<U>> mat;Compiler(Writer&w_,U b):w(w_),cur(b){auto alloc=[&](){return cur++;};z=alloc();neg=alloc();inserted=alloc();anchorOK=alloc();useAnchor=alloc();eligible=alloc();better=alloc();equal=alloc();seen=alloc();for(auto *v:{&blockOK,&firstBlock,&lastBlock,&inside,&scatter})for(U &x:*v)x=alloc();for(U&x:count0)x=alloc();for(U&x:count1)x=alloc();for(U i=0;i<rows.size();i++)en.push_back(alloc());for(U i=0;i<variants.size();i++)chosen.push_back(alloc());for(U i=0;i<NC;i++)inactive.push_back(alloc());for(U &x:temp)x=alloc();for(U &x:busy)x=alloc();for(U &x:source)x=alloc();for(U &x:cnt)x=alloc();for(int i=0;i<(int)rows.size();i++){selected.push_back(alloc());baseSelected.push_back(alloc());slot.push_back({});for(U &x:slot.back())x=alloc();}full=alloc();replace=alloc();take=alloc();hasP=alloc();hasS=alloc();member=alloc();int d=0;for(auto&r:rows)d=max(d,int(r.vs.size())-1);for(int j=0;j<=d;j++)eq.push_back(alloc());for(int j=0;j<d;j++){mat.push_back({});for(int k=0;k<=d;k++)mat.back().push_back(alloc());}w.bits=cur;ifstream f("prev/mask_groups.txt");set<U> m;for(auto&g:masks)for(U&x:g){f>>x;assert(x<b&&m.insert(x).second);}assert(f&&m.size()==NC*12);}
void gate(Gate g){w.put(g);}void clear(U x){gate(op(64,0,0,0,x));}void setb(U x){gate(op(65,0,0,0,x));}void xorB(U x,U y){gate(op(194,0,0,0,x,y));}U positive(U x){if(!(x&NEG))return x;setb(neg);xorB(neg,x&~NEG);return neg;}void push(U x){gate(op(129,0,0,0,0,positive(x)));}void pop(){gate(op(1));}void cx(U a,U b){gate(op(33,a,b));}void ccx(const Cell&c,int u){gate(op(49,c.base+2*u,c.base+2*u+1,ladder[u]));}void copy(U x,U y){clear(x);xorB(x,y);}
void initPreview(){
 // At this boundary residuals have been normalized but not shifted by the label.
 // The virtual pivot (group zero) represents the all-zero residual.
 for(int i=0;i<NC;i++){setb(inactive[i]);for(U b:masks[i])gate(op(192,0,0,0,inactive[i],b));}
 for(int i=0;i<(int)rows.size();i++){
  auto&r=rows[i];int d=r.vs.size()-1;setb(en[i]);for(int j=0;j<d;j++)for(int k=j;k<=d;k++)clear(mat[j][k]);
  map<unsigned,vector<int>> cons;for(int p=r.start;p<=r.end;p++){unsigned code=0;for(int k=0;k<=d;k++){int v=r.vs[k];if(find(cells[p].ids.begin(),cells[p].ids.end(),v)!=cells[p].ids.end())code|=1u<<(k==0?d:k-1);}if(code)cons[code].push_back(p);}
  for(auto &[code,ps]:cons){clear(z);for(int p:ps)gate(op(193,0,0,0,z,inactive[p]));push(z);
   for(int j=0;j<=d;j++){if(code>>j&1)setb(eq[j]);else clear(eq[j]);}
   for(int j=0;j<d;j++){push(eq[j]);copy(inserted,mat[j][j]);push(inserted);for(int k=j;k<=d;k++)xorB(eq[k],mat[j][k]);pop();push(inserted|NEG);for(int k=j;k<=d;k++){copy(mat[j][k],eq[k]);clear(eq[k]);}pop();pop();}
   gate(op(192,0,0,0,en[i],eq[d]));pop();
  }
  copy(chosen[r.vs[0]],en[i]);for(int j=d-1;j>=0;j--){U x=chosen[r.vs[j+1]];clear(x);push(en[i]);push(mat[j][j]);copy(x,mat[j][d]);for(int k=j+1;k<d;k++){push(mat[j][k]);xorB(x,chosen[r.vs[k+1]]);pop();}pop();pop();}
 }
 schedule();
}
// Exact maximum-cardinality interval scheduling at fixed bank capacity. A finishing
// row releases its slot before a same-time starter acquires it.
template<size_t N>void inc(array<U,N>& v){
 // A lower digit is read before the recursive suffix and toggled on return.
 for(size_t i=0;i+1<N;++i)push(v[i]);
 for(size_t i=N;i-->0;){gate(op(66,0,0,0,v[i]));if(i)pop();}
}
void dec4(){for(int k=3;k>=1;k--){for(int b=0;b<k;b++)push(cnt[b]|NEG);gate(op(66,0,0,0,cnt[k]));for(int b=0;b<k;b++)pop();}gate(op(66,0,0,0,cnt[0]));}
void scheduleMode(bool alt){
 // Sweep a live cardinality rather than recounting every overlapping row.
 // Only selected intervals decrement the counter at their known end.
 for(U x:selected)clear(x);for(U x:cnt)clear(x);
 vector<int> activeOrder,ends;for(int i=0;i<(int)rows.size();i++)if(!alt?!rows[i].anchor:rows[i].alt){assert(rows[i].start<rows[i].end);activeOrder.push_back(i);ends.push_back(i);}
 sort(ends.begin(),ends.end(),[](int a,int b){return rows[a].end<rows[b].end;});size_t ep=0;
 for(int i:activeOrder){while(ep<ends.size()&&rows[ends[ep]].end<=rows[i].start){int j=ends[ep++];assert(j<i);push(selected[j]);dec4();pop();}
  vector<int> overlap;for(int j:activeOrder){if(j>=i)break;if(rows[j].end>rows[i].start)overlap.push_back(j);}
  if(alt&&rows[i].anchor)push(inside[(rows[i].start-AS)/64]);push(en[i]);
  setb(full);unsigned cap=alt?13:14;for(int b=0;b<4;b++){push(cnt[b]^((cap>>b&1)?NEG:0));clear(full);pop();}push(full|NEG);setb(selected[i]);inc(cnt);pop();
  push(full);clear(replace);sort(overlap.begin(),overlap.end(),[](int a,int b){return rows[a].end>rows[b].end;});for(int j:overlap){if(rows[j].end<=rows[i].end)break;push(replace|NEG);push(selected[j]);clear(selected[j]);setb(selected[i]);setb(replace);pop();pop();}pop();pop();if(alt&&rows[i].anchor)pop();
 }
}
void schedule(){
 clear(seen);clear(anchorOK);
 for(int b=0;b<BLOCKS;b++){
  setb(blockOK[b]);for(int p=AS+64*b;p<AS+64*(b+1);p++)gate(op(192,0,0,0,blockOK[b],inactive[p]));
  copy(inside[b],seen);clear(firstBlock[b]);push(blockOK[b]);gate(op(193,0,0,0,anchorOK,seen));push(seen|NEG);setb(firstBlock[b]);pop();setb(seen);pop();
 }
 clear(seen);for(int b=BLOCKS-1;b>=0;b--){push(seen|NEG);clear(inside[b]);pop();clear(lastBlock[b]);push(blockOK[b]);push(seen|NEG);setb(lastBlock[b]);pop();setb(seen);pop();}

 scheduleMode(false);for(U x:count0)clear(x);for(int j=0;j<(int)rows.size();j++){copy(baseSelected[j],selected[j]);push(selected[j]);inc(count0);pop();}
 scheduleMode(true);for(U x:count1)clear(x);setb(count1[0]);for(int j=0;j<(int)rows.size();j++){push(selected[j]);inc(count1);pop();}
 // lexicographic binary compare, choose anchor portfolio only on strict improvement
 clear(better);setb(equal);for(int k=9;k>=0;k--){push(equal);push(count1[k]);push(count0[k]|NEG);setb(better);pop();pop();copy(eligible,count0[k]);xorB(eligible,count1[k]);push(eligible);clear(equal);pop();pop();}
 clear(useAnchor);push(anchorOK);push(better);setb(useAnchor);pop();pop();
 push(useAnchor|NEG);for(int j=0;j<(int)rows.size();j++)copy(selected[j],baseSelected[j]);for(int b=0;b<BLOCKS;b++){clear(firstBlock[b]);clear(lastBlock[b]);}pop();
 }
void score(array<U,10>&out){for(int i=0;i<10;i++)copy(out[i],count0[i]);push(useAnchor);for(int i=0;i<10;i++)copy(out[i],count1[i]);pop();}

void finish(){for(U x=cur;x-->z;)clear(x);}
// A binary product tree supplies 5 pair products once, their bundled XOR
// is broadcast to the active cache forest, then the data chart is restored.
void compute_bundle(const Cell&c){
 for(int u=0;u<6;u++)gate(op(18,ladder[u]));for(int u=0;u<4;u++)ccx(c,u);
 clear(hasP);for(int j:c.pivots){push(en[j]);setb(hasP);pop();for(int h=0;h<NR;h++){push(slot[j][h]);cx(hosts[h],ladder[4]);cx(ladder[4],hosts[h]);pop();}}
 bool inBlocks=c.index>=AS;int b=inBlocks?(c.index-AS)/64:0;bool last=inBlocks&&(c.index-AS)%64==63;
 if(last){push(lastBlock[b]);setb(hasP);cx(hosts.back(),ladder[4]);cx(ladder[4],hosts.back());pop();}
 push(hasP|NEG);ccx(c,4);pop();ccx(c,5);
 clear(hasS);for(int j:c.starters){push(en[j]);setb(hasS);pop();if(rows[j].anchor)for(int h=0;h<NR;h++){push(slot[j][h]);if(h!=NR-1)cx(hosts.back(),hosts[h]);pop();}}
 for(U x:source)clear(x);
 map<int,vector<int>> R;for(int v:c.ids){int j=variants[v].row;if(rows[j].end!=c.index)R[j].push_back(v);}
 for(auto&[j,vs]:R){clear(member);for(int v:vs)xorB(member,chosen[v]);push(member);for(int h=0;h<NR;h++)gate(op(193,0,0,0,source[h],slot[j][h]));pop();}
 bool anchorSrc=inBlocks;
 if(R.empty()&&!anchorSrc)return;
 push(hasP|NEG);for(int u=0;u<4;u++)cx(ladder[u],ladder[4]);pop();for(int h=0;h<NR;h++)gate(op(161,ladder[4],hosts[h],0,0,source[h]));if(anchorSrc){if(last){gate(op(161,ladder[4],hosts.back(),0,0,firstBlock[b]));}else gate(op(161,ladder[4],hosts.back(),0,0,scatter[b]));}push(hasP|NEG);for(int u=3;u>=0;u--)cx(ladder[u],ladder[4]);pop();
}
void retire_pair(const Cell&c,int u){U t=ladder[u],a=c.base+2*u,b=a+1;if(u!=4){gate(op(80,t,0,0,c.mask));gate(op(160,a,b,0,0,c.mask));return;}
 for(int j:c.starters){push(en[j]);for(int h=0;h<NR;h++){push(slot[j][h]);cx(hosts[h],t);pop();}if(rows[j].anchor)cx(hosts.back(),t);push(hasP|NEG);for(int k=0;k<4;k++)cx(ladder[k],t);pop();pop();}
 push(hasS|NEG);gate(op(80,t,0,0,c.mask));gate(op(160,a,b,0,0,c.mask));push(hasP);for(int k=0;k<4;k++)gate(op(160,c.base+2*k,c.base+2*k+1,0,0,c.mask));pop();pop();
}

};

struct OrigCompiler{Writer&w;U cur,z,neg,inserted;vector<U> en,chosen,inactive,selected,baseSelected;U anchorOK,useAnchor,eligible,better,equal,seen;array<U,BLOCKS> blockOK,firstBlock,lastBlock,inside,scatter;array<U,10> count0,count1;vector<array<U,NR>> slot;array<U,NR> busy,source;array<U,4> cnt;U full,replace,take,hasP,hasS,member;array<U,NR> temp;array<array<U,12>,NC> masks;vector<U> eq;vector<vector<U>> mat;OrigCompiler(Writer&w_,U b):w(w_),cur(b){auto alloc=[&](){return cur++;};z=alloc();neg=alloc();inserted=alloc();anchorOK=alloc();useAnchor=alloc();eligible=alloc();better=alloc();equal=alloc();seen=alloc();for(auto *v:{&blockOK,&firstBlock,&lastBlock,&inside,&scatter})for(U &x:*v)x=alloc();for(U&x:count0)x=alloc();for(U&x:count1)x=alloc();for(U i=0;i<rows.size();i++)en.push_back(alloc());for(U i=0;i<variants.size();i++)chosen.push_back(alloc());for(U i=0;i<NC;i++)inactive.push_back(alloc());for(U &x:temp)x=alloc();for(U &x:busy)x=alloc();for(U &x:source)x=alloc();for(U &x:cnt)x=alloc();for(int i=0;i<(int)rows.size();i++){selected.push_back(alloc());baseSelected.push_back(alloc());slot.push_back({});for(U &x:slot.back())x=alloc();}full=alloc();replace=alloc();take=alloc();hasP=alloc();hasS=alloc();member=alloc();int d=0;for(auto&r:rows)d=max(d,int(r.vs.size())-1);for(int j=0;j<=d;j++)eq.push_back(alloc());for(int j=0;j<d;j++){mat.push_back({});for(int k=0;k<=d;k++)mat.back().push_back(alloc());}w.bits=cur;ifstream f("prev/mask_groups.txt");set<U> m;for(auto&g:masks)for(U&x:g){f>>x;assert(x<b&&m.insert(x).second);}assert(f&&m.size()==NC*12);}
void gate(Gate g){w.put(g);}void clear(U x){gate(op(64,0,0,0,x));}void setb(U x){gate(op(65,0,0,0,x));}void xorB(U x,U y){gate(op(194,0,0,0,x,y));}U positive(U x){if(!(x&NEG))return x;setb(neg);xorB(neg,x&~NEG);return neg;}void push(U x){gate(op(129,0,0,0,0,positive(x)));}void pop(){gate(op(1));}void cx(U a,U b){gate(op(33,a,b));}void ccx(const Cell&c,int u){gate(op(49,c.base+2*u,c.base+2*u+1,ladder[u]));}void copy(U x,U y){clear(x);xorB(x,y);}
void init(){
 for(int i=0;i<NC;i++){setb(inactive[i]);for(U b:masks[i])gate(op(192,0,0,0,inactive[i],b));}
 for(int i=0;i<(int)rows.size();i++){
  auto&r=rows[i];int d=r.vs.size()-1;setb(en[i]);for(int j=0;j<d;j++)for(int k=j;k<=d;k++)clear(mat[j][k]);
  map<unsigned,vector<int>> cons;for(int p=r.start;p<=r.end;p++){unsigned code=0;for(int k=0;k<=d;k++){int v=r.vs[k];if(find(cells[p].ids.begin(),cells[p].ids.end(),v)!=cells[p].ids.end())code|=1u<<(k==0?d:k-1);}if(code)cons[code].push_back(p);}
  for(auto &[code,ps]:cons){clear(z);for(int p:ps)gate(op(193,0,0,0,z,inactive[p]));push(z);
   for(int j=0;j<=d;j++){if(code>>j&1)setb(eq[j]);else clear(eq[j]);}
   for(int j=0;j<d;j++){push(eq[j]);copy(inserted,mat[j][j]);push(inserted);for(int k=j;k<=d;k++)xorB(eq[k],mat[j][k]);pop();push(inserted|NEG);for(int k=j;k<=d;k++){copy(mat[j][k],eq[k]);clear(eq[k]);}pop();pop();}
   gate(op(192,0,0,0,en[i],eq[d]));pop();
  }
  copy(chosen[r.vs[0]],en[i]);for(int j=d-1;j>=0;j--){U x=chosen[r.vs[j+1]];clear(x);push(en[i]);push(mat[j][j]);copy(x,mat[j][d]);for(int k=j+1;k<d;k++){push(mat[j][k]);xorB(x,chosen[r.vs[k+1]]);pop();}pop();pop();}
 }
 schedule();
}
// Exact maximum-cardinality interval scheduling at fixed bank capacity. A finishing
// row releases its slot before a same-time starter acquires it.
template<size_t N>void inc(array<U,N>&v){for(int k=N-1;k>=1;k--){for(int b=0;b<k;b++)push(v[b]);gate(op(66,0,0,0,v[k]));for(int b=0;b<k;b++)pop();}gate(op(66,0,0,0,v[0]));}
void scheduleMode(bool alt){
 for(U x:selected)clear(x);
 for(int i=0;i<(int)rows.size();i++){
  if((!alt&&rows[i].anchor)||(alt&&!rows[i].alt))continue;
  vector<int> overlap;for(int j=0;j<i;j++)if(rows[j].end>rows[i].start&&(!alt?!rows[j].anchor:rows[j].alt))overlap.push_back(j);
  if(alt&&rows[i].anchor)push(inside[(rows[i].start-AS)/64]);push(en[i]);for(U x:cnt)clear(x);
  for(int j:overlap){push(selected[j]);inc(cnt);pop();}
  setb(full);unsigned cap=alt?13:14;for(int b=0;b<4;b++){push(cnt[b]^((cap>>b&1)?NEG:0));clear(full);pop();}push(full|NEG);setb(selected[i]);pop();
  push(full);clear(replace);sort(overlap.begin(),overlap.end(),[](int a,int b){return rows[a].end>rows[b].end;});for(int j:overlap){if(rows[j].end<=rows[i].end)break;push(replace|NEG);push(selected[j]);clear(selected[j]);setb(selected[i]);setb(replace);pop();pop();}pop();pop();if(alt&&rows[i].anchor)pop();
 }
}
void schedule(){
 clear(seen);clear(anchorOK);
 for(int b=0;b<BLOCKS;b++){
  setb(blockOK[b]);for(int p=AS+64*b;p<AS+64*(b+1);p++)gate(op(192,0,0,0,blockOK[b],inactive[p]));
  copy(inside[b],seen);clear(firstBlock[b]);push(blockOK[b]);gate(op(193,0,0,0,anchorOK,seen));push(seen|NEG);setb(firstBlock[b]);pop();setb(seen);pop();
 }
 clear(seen);for(int b=BLOCKS-1;b>=0;b--){push(seen|NEG);clear(inside[b]);pop();clear(lastBlock[b]);push(blockOK[b]);push(seen|NEG);setb(lastBlock[b]);pop();setb(seen);pop();}

 scheduleMode(false);for(U x:count0)clear(x);for(int j=0;j<(int)rows.size();j++){copy(baseSelected[j],selected[j]);push(selected[j]);inc(count0);pop();}
 scheduleMode(true);for(U x:count1)clear(x);setb(count1[0]);for(int j=0;j<(int)rows.size();j++){push(selected[j]);inc(count1);pop();}
 // lexicographic binary compare, choose anchor portfolio only on strict improvement
 clear(better);setb(equal);for(int k=9;k>=0;k--){push(equal);push(count1[k]);push(count0[k]|NEG);setb(better);pop();pop();copy(eligible,count0[k]);xorB(eligible,count1[k]);push(eligible);clear(equal);pop();pop();}
 clear(useAnchor);push(anchorOK);push(better);setb(useAnchor);pop();pop();
 push(useAnchor|NEG);for(int j=0;j<(int)rows.size();j++)copy(selected[j],baseSelected[j]);for(int b=0;b<BLOCKS;b++){clear(firstBlock[b]);clear(lastBlock[b]);}pop();
 finalize();
}
void finalize(){
 for(int b=0;b<BLOCKS;b++){copy(scatter[b],firstBlock[b]);gate(op(193,0,0,0,scatter[b],lastBlock[b]));}
 for(U x:busy)clear(x);copy(busy[NR-1],useAnchor);for(auto&ss:slot)for(U x:ss)clear(x);
 for(auto&c:cells){for(int j:c.pivots)for(int h=0;h<NR;h++){push(slot[j][h]);clear(busy[h]);pop();}for(int j:c.starters){push(selected[j]);clear(take);for(int h=0;h<NR;h++){push(take|NEG);push(busy[h]|NEG);setb(slot[j][h]);setb(busy[h]);setb(take);pop();pop();}pop();}}
 for(int j=0;j<(int)rows.size();j++){copy(en[j],selected[j]);push(en[j]|NEG);for(int v:rows[j].vs)clear(chosen[v]);pop();}
}
void finish(){for(U x=cur;x-->z;)clear(x);}
// A binary product tree supplies 5 pair products once, their bundled XOR
// is broadcast to the active cache forest, then the data chart is restored.
void compute_bundle(const Cell&c){
 for(int u=0;u<6;u++)gate(op(18,ladder[u]));for(int u=0;u<4;u++)ccx(c,u);
 clear(hasP);for(int j:c.pivots){push(en[j]);setb(hasP);pop();for(int h=0;h<NR;h++){push(slot[j][h]);cx(hosts[h],ladder[4]);cx(ladder[4],hosts[h]);pop();}}
 bool inBlocks=c.index>=AS;int b=inBlocks?(c.index-AS)/64:0;bool last=inBlocks&&(c.index-AS)%64==63;
 if(last){push(lastBlock[b]);setb(hasP);cx(hosts.back(),ladder[4]);cx(ladder[4],hosts.back());pop();}
 push(hasP|NEG);ccx(c,4);pop();ccx(c,5);
 clear(hasS);for(int j:c.starters){push(en[j]);setb(hasS);pop();if(rows[j].anchor)for(int h=0;h<NR;h++){push(slot[j][h]);if(h!=NR-1)cx(hosts.back(),hosts[h]);pop();}}
 for(U x:source)clear(x);
 map<int,vector<int>> R;for(int v:c.ids){int j=variants[v].row;if(rows[j].end!=c.index)R[j].push_back(v);}
 for(auto&[j,vs]:R){clear(member);for(int v:vs)xorB(member,chosen[v]);push(member);for(int h=0;h<NR;h++)gate(op(193,0,0,0,source[h],slot[j][h]));pop();}
 bool anchorSrc=inBlocks;
 if(R.empty()&&!anchorSrc)return;
 push(hasP|NEG);for(int u=0;u<4;u++)cx(ladder[u],ladder[4]);pop();for(int h=0;h<NR;h++)gate(op(161,ladder[4],hosts[h],0,0,source[h]));if(anchorSrc){if(last){gate(op(161,ladder[4],hosts.back(),0,0,firstBlock[b]));}else gate(op(161,ladder[4],hosts.back(),0,0,scatter[b]));}push(hasP|NEG);for(int u=3;u>=0;u--)cx(ladder[u],ladder[4]);pop();
}
void retire_pair(const Cell&c,int u){U t=ladder[u],a=c.base+2*u,b=a+1;if(u!=4){gate(op(80,t,0,0,c.mask));gate(op(160,a,b,0,0,c.mask));return;}
 for(int j:c.starters){push(en[j]);for(int h=0;h<NR;h++){push(slot[j][h]);cx(hosts[h],t);pop();}if(rows[j].anchor)cx(hosts.back(),t);push(hasP|NEG);for(int k=0;k<4;k++)cx(ladder[k],t);pop();pop();}
 push(hasS|NEG);gate(op(80,t,0,0,c.mask));gate(op(160,a,b,0,0,c.mask));push(hasP);for(int k=0;k<4;k++)gate(op(160,c.base+2*k,c.base+2*k+1,0,0,c.mask));pop();pop();
}

};
// Whole-oracle finite-field coordinate rotation, selected using only public masks.
constexpr L PRE=26881740;
constexpr int SHIFT=127;
U mulgf(U a,U b){U z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&4096)a^=0x1053;}return z;}
U powgf(U a,U n){U z=1;while(n){if(n&1)z=mulgf(z,a);n>>=1;a=mulgf(a,a);}return z;}
vector<Gate> qlinear(const vector<U>&q,U x){assert(q.size()==12);array<U,12> a{};for(int j=0;j<12;j++){U c=mulgf(x,1u<<j);for(int i=0;i<12;i++)if(c>>i&1)a[i]|=1u<<j;}vector<Gate> g;for(int j=0;j<12;j++){int i=j;while(i<12&&!(a[i]>>j&1))i++;assert(i<12);if(i!=j){swap(a[i],a[j]);g.push_back(op(34,q[i],q[j]));}for(int k=0;k<12;k++)if(k!=j&&(a[k]>>j&1)){a[k]^=a[j];g.push_back(op(33,q[j],q[k]));}}for(int j=0;j<12;j++)assert(a[j]==1u<<j);reverse(g.begin(),g.end());for(U x0=0;x0<4096;x0++){array<bool,12> t{};for(int j=0;j<12;j++)t[j]=x0>>j&1;auto idx=[&](U b){return find(q.begin(),q.end(),b)-q.begin();};for(auto v:g){int a=idx(v.a),b=idx(v.b);if(v.op==33)t[b]^=t[a];else swap(t[a],t[b]);}U out=0;for(int j=0;j<12;j++)out|=U(t[j])<<j;assert(out==mulgf(x,x0));}return g;}
int main(int ac,char**av){assert(ac==3);plan();Reader r(av[1]);assert(r.Q==889&&r.B==229563&&r.counts[0]==85491660&&r.counts[1]==333648);
 vector<vector<U>> E(4095),S(70);for(auto p:r.regs){U n,k;memcpy(&n,p.ptr,4);memcpy(&k,p.ptr+4,4);string nm(p.ptr+8,n);assert(k==12);vector<U> x(k);for(U j=0;j<k;j++){memcpy(&x[j],p.ptr+8+n+4*j,4);assert(bool(x[j]>>31)==(nm[0]=='S'));x[j]&=0x7fffffff;}if(nm[0]=='S')S.at(stoi(nm.substr(1)))=x;else if(nm[0]=='E')E.at(stoi(nm.substr(1)))=x;else abort();}for(int j=0;j<4095;j++)for(int k=0;k<12;k++)assert(E[j][k]==12*j+k);for(int j=0;j<70;j++)for(int k=0;k<12;k++)assert(S[j][k]==12*j+k);
 // The copied prefix contains only classical operations and diagonal Z compensation.
 set<U> used;int depth=0;L diag=0;for(L i=0;i<PRE;i++){auto g=r.read(i);int k=g.op&127;if(g.op==129)depth++;else if(k==1)depth--;if(k==16){assert(g.op&128);assert(g.a<840);diag++;}else assert(k==0||k==1||k==64||k==65||k==66);if(k==64||k==65||k==66)used.insert(g.bit);if(g.op&128)used.insert(g.cond);}cout<<"prefix diagonal "<<diag<<endl;assert(!depth&&diag==2966); // 840 initial syndrome Z plus 2126 label compensation
 // Allocate disjoint preview addresses; original public/quantum registers never modified by scoring.
 U cur=r.B+128;unordered_map<U,U> rb;for(U i:used)rb.emplace(i,cur++);U begin=r.B+128,end=cur;unordered_map<U,U> hold;for(U i:used)hold.emplace(i,cur++);array<U,840> phase,holdPhase;for(U& x:phase)x=cur++;for(U& x:holdPhase)x=cur++;U previewEnd=cur;
 U choose=r.B,eq=r.B+1,tmp=r.B+2,ca=r.B+3,cb=r.B+4,ab=r.B+5;array<U,16> score0,score1;array<U,13> inactive;array<U,10> saved;for(int i=0;i<16;i++){score0[i]=r.B+8+i;score1[i]=r.B+24+i;}for(int i=0;i<13;i++)inactive[i]=r.B+40+i;for(int i=0;i<10;i++)saved[i]=r.B+53+i;
 r.reset();Writer w(r,cur);Compiler c(w,cur);for(auto&word:c.masks)for(U &b:word)b=rb.at(b);
 auto clear=[&](U x){w.put(op(64,0,0,0,x));};auto set=[&](U x){w.put(op(65,0,0,0,x));};auto xb=[&](U x,U y){w.put(op(194,0,0,0,x,y));};auto cp=[&](U x,U y){clear(x);xb(x,y);};auto push=[&](U x){w.put(op(129,0,0,0,0,x));};auto pop=[&](){w.put(op(1));};

 constexpr L plannerEnd=48568483, plannerStart=41694603;
 constexpr U oldBase=155316;
 {
   Writer check(r,oldBase); OrigCompiler reference(check,oldBase);reference.init();
   assert(check.ops.size()==plannerEnd-plannerStart);check.write("planner_check.kmb");
   Reader expected("planner_check.kmb");
   vector<int> group(r.B,-1);for(int i=0;i<NC;i++)for(U x:reference.masks[i])group[x]=i;
   r.reset();L shears=0;
   for(L i=0;i<plannerEnd;i++){auto g=r.read(i);
     if(i>=plannerStart)assert(g==expected.read(i-plannerStart));
     if(i>=PRE&&(g.op&64)&&group.at(g.bit)>=0){
       assert(g.op==194&&g.cond<r.B&&group[g.bit]==group[g.cond]&&g.bit!=g.cond);shears++;
     }
   }
   cout<<"planner verified, post-prefix same-word shears "<<shears<<endl;
 }
 U high=w.bits;OrigCompiler original(w,oldBase);w.bits=high;
 vector<U> sources,dests,winningPlan;
 auto collect=[&](auto &s,auto &d){
   assert(s.size()==d.size());sources.insert(sources.end(),s.begin(),s.end());dests.insert(dests.end(),d.begin(),d.end());
 };
 collect(c.selected,original.selected);collect(c.chosen,original.chosen);
 collect(c.firstBlock,original.firstBlock);collect(c.lastBlock,original.lastBlock);
 sources.push_back(c.useAnchor);dests.push_back(original.useAnchor);
 for(size_t i=0;i<sources.size();i++)winningPlan.push_back(w.bits++);
 auto evaluate=[&](int sh,array<U,16>&score){for(U b=begin;b<end;b++)clear(b);for(U b:phase)clear(b);for(int j=0;j<4095;j++)for(int k=0;k<12;k++)xb(rb.at(E[j][k]),E[(j+4095-sh)%4095][k]);r.reset();L nn=w.ops.size();for(L i=0;i<PRE;i++){auto g=r.read(i);int k=g.op&127;if(k==16){xb(phase[g.a],rb.at(g.cond));continue;}if(k==64||k==65||k==66)g.bit=rb.at(g.bit);if(g.op&128)g.cond=rb.at(g.cond);w.put(g);}c.initPreview();c.score(saved);for(U b:inactive)clear(b);for(U b:c.inactive){push(b);c.inc(inactive);pop();}for(int i=0;i<16;i++){clear(score[i]);if(i<10)xb(score[i],saved[i]);}
 // score = selected cache pivots + 11 * zero cells. Exact binary full adders.
 for(int sh:{0,1,3}){clear(ca);U carry=ca,next=cb;for(int i=0;i<16;i++){clear(next);int k=i-sh;if(k>=0&&k<13){U b=inactive[k];cp(ab,score[i]);xb(ab,b);push(score[i]);w.put(op(193,0,0,0,next,b));pop();push(carry);w.put(op(193,0,0,0,next,ab));pop();xb(score[i],b);}else{push(carry);w.put(op(193,0,0,0,next,score[i]));pop();}xb(score[i],carry);swap(carry,next);}}
 cout<<"preview rotation "<<sh<<" added "<<w.ops.size()-nn<<endl;};

 // Keep state and phase information for the better of the first two rotations.
 // The original strict comparison chooses the first occurrence on ties.
 U winner1=r.B+64,winner2=r.B+65;
 auto compare=[&](){
   clear(choose);set(eq);
   for(int k=15;k>=0;k--){
     push(eq);push(score1[k]);cp(tmp,score0[k]);w.put(op(66,0,0,0,tmp));
     w.put(op(193,0,0,0,choose,tmp));pop();pop();
     cp(tmp,score0[k]);xb(tmp,score1[k]);w.put(op(192,0,0,0,eq,tmp));
   }
 };
 auto remember=[&](){
   for(size_t j=0;j<sources.size();j++)cp(winningPlan[j],sources[j]);
   for(U i:used)cp(hold.at(i),rb.at(i));
   for(int q=0;q<840;++q)cp(holdPhase[q],phase[q]);
 };
 struct Rotation { vector<Gate> forward; vector<pair<int,int>> swaps; };
 auto transform=[&](int shift){
   Rotation out;
   for(int j=0;j<70;j++){
     auto circuit=qlinear(S[j],powgf(2,(j+1)*shift%4095));
     out.forward.insert(out.forward.end(),circuit.begin(),circuit.end());
   }
   vector<bool> seen(4095);
   for(int i=0;i<4095;i++)if(!seen[i]){
     seen[i]=true;
     for(int j=(i+shift)%4095;j!=i;j=(j+shift)%4095){
       assert(!seen[j]);seen[j]=true;out.swaps.emplace_back(i,j);
     }
   }
   return out;
 };
 int extra=1365;
 auto first=transform(SHIFT),second=transform(extra);
 evaluate(0,score0);remember();c.finish();
 evaluate(SHIFT,score1);compare();cp(winner1,choose);
 push(choose);remember();for(int k=0;k<16;k++)cp(score0[k],score1[k]);pop();c.finish();
 evaluate(extra,score1);compare();cp(winner2,choose);
 push(winner2);clear(winner1);remember();pop();c.finish();
 for(auto [label,tr]: {pair<U,const Rotation*>{winner1,&first},{winner2,&second}}){
   push(label);for(auto gate:tr->forward)w.put(gate);pop();
 }
 for(U i:used)cp(i,hold.at(i));
 for(int q=0;q<840;q++)w.put(op(144,q,0,0,0,holdPhase[q]));
 for(U b=begin;b<previewEnd;b++)clear(b);
 for(U b=r.B;b<r.B+128;b++)if(b!=winner1&&b!=winner2)clear(b);
 r.reset();for(L i=0;i<r.counts[0];i++){auto g=r.read(i);if(i==plannerStart){original.finish();
      for(size_t j=0;j<dests.size();j++){cp(dests[j],winningPlan[j]);clear(winningPlan[j]);}
      original.finalize();}
    if(i>=PRE&&(i<plannerStart||i>=plannerEnd))w.put(g);}
 for(auto [label,tr]: {pair<U,const Rotation*>{winner1,&first},{winner2,&second}}){
   push(label);
   for(auto it=tr->swaps.rbegin();it!=tr->swaps.rend();++it){
     for(int k=0;k<12;k++){U a=E[it->first][k],b=E[it->second][k];xb(a,b);xb(b,a);xb(a,b);}
   }
   for(auto it=tr->forward.rbegin();it!=tr->forward.rend();++it)w.put(*it);
   pop();clear(label);
 }
 assert(w.a[2].size()==r.counts[1]);
 w.write(av[2]);cout<<"3 rotations 0 127 "<<extra<<" ops "<<w.ops.size()<<" bits "<<w.bits<<endl;
}
