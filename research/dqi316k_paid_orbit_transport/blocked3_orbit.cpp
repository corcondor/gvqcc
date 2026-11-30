#include "native.hpp"
// #360 exact dual-coordinate gauge selector, reconstructed from the published source.
// New admission: the #372 core, before the #356 shadow/Toeplitz suffix. Its prefix up to CUT is unchanged.
constexpr L CUT=391392924;constexpr U NORMAL=154959,OL=693595,OB=693607,OM=693619,SCOPE=692730;
constexpr int N=4025,F=4096,K=2131;
int ex[8190],lg[4096];int mul(int a,int b){return a&&b?ex[lg[a]+lg[b]]:0;}int inv(int a){assert(a);return ex[4095-lg[a]];}
struct Extra{vector<unsigned char>ops;vector<U> a8,a9;void put(Gate g){assert(!(g.op&48));ops.push_back(g.op);if(g.op&64)a8.push_back(g.bit);if(g.op&128)a9.push_back(g.cond);}void zero(U b){put({64,0,0,0,b});}void one(U b){put({65,0,0,0,b});}void flip(U b){put({66,0,0,0,b});}void cx(U a,U b){assert(a!=b);put({194,0,0,0,b,a});}void clearif(U b,U a){put({192,0,0,0,b,a});}void setif(U b,U a){put({193,0,0,0,b,a});}void push(U b){put({129,0,0,0,0,b});}void pop(){put({1});}void clear(U b,int n=12){for(int i=0;i<n;i++)zero(b+i);}void copy(U a,U b,int n=12){for(int i=0;i<n;i++){zero(b+i);cx(a+i,b+i);}}void add(U a,U b,int n=12){for(int i=0;i<n;i++)cx(a+i,b+i);}void fmadd(U a,U b,int c){for(int i=0;i<12;i++){int z=mul(1<<i,c);for(int j=0;j<12;j++)if(z>>j&1)cx(a+j,b+i);}}
 void write(Reader&r,string p,U B){r.reset();vector<U>stack;for(L i=0;i<CUT;i++){Gate g=r.read(i);if(g.op==129)stack.push_back(g.cond);if(g.op==1){assert(!stack.empty());stack.pop_back();}}assert(stack==vector<U>{SCOPE});auto first=r.read(CUT);assert(first.op==64&&first.bit==154884);r.idx[8]--;
 ofstream o(p,ios::binary);assert(o);o.write(r.data,16);U h[4]={2,r.Q,B,r.Nreg};o.write((char*)h,16);L c[9];copy_n(r.counts,9,c);c[0]+=ops.size();c[4]+=a8.size();c[5]+=a9.size();o.write((char*)c,72);auto write=[&](const char*d,L n){while(n){L z=min(n,L(64)<<20);o.write(d,z);d+=z;n-=z;}};auto packet=[&](L t,const char*d,L n){o.write((char*)&t,8);o.write((char*)&n,8);if(n)write(d,n);};for(auto z:r.regs)packet(0,z.ptr,z.len);for(L t=1;t<=11;t++){L off=t==1?CUT:t<=9?4*r.idx[t]:r.P[t].len;const char* a=t==1?(char*)ops.data():t==8?(char*)a8.data():t==9?(char*)a9.data():nullptr;L n=t==1?ops.size():t==8?a8.size()*4:t==9?a9.size()*4:0;assert(off<=r.P[t].len);L len=r.P[t].len+n;o.write((char*)&t,8);o.write((char*)&len,8);if(off)write(r.P[t].ptr,off);if(n)write(a,n);if(r.P[t].len>off)write(r.P[t].ptr+off,r.P[t].len-off);}assert(o.good());cerr<<"full Q="<<r.Q<<" B="<<B<<" paid="<<c[1]<<" ops="<<c[0]<<" insert="<<ops.size()<<"\n";}
};
int main(int argc,char**argv){assert(argc==5);Reader r(argv[1]);assert(r.Q==900&&r.B==796001&&r.counts[0]==437615779&&r.counts[1]==317958);int x=1;for(int i=0;i<4095;i++){ex[i]=ex[i+4095]=x;lg[x]=i;x<<=1;if(x&4096)x^=0x1053;}assert(x==1);array<int,N> C;ifstream f(argv[2]);for(auto &v:C)f>>v;assert(f&&set<int>(C.begin(),C.end()).size()==N&&C.back()==0&&find(C.begin(),C.end(),K)==C.end());

 int NA=stoi(argv[4]);assert(NA>=0&&NA<=32);
 constexpr int SAMPLE=1024,TOP=8,CB=5;
 vector<int> indices(N);iota(indices.begin(),indices.end(),0);mt19937 rng(20261129);shuffle(indices.begin(),indices.end(),rng);indices.resize(8);
 for(int i=0;i<N && indices.size()<12;i++){int a=C[i],v=a;for(int j=0;j<4;j++)v=mul(v,v);if(v==a&&find(indices.begin(),indices.end(),i)==indices.end())indices.push_back(i);}
 assert(NA<=12);
 Extra w;U WORD=r.B,NU=WORD+12*4096,DIFF=NU+12,COUNT=DIFF+12,GT=COUNT+12,EQ=GT+1,NZ=EQ+1,NEWL=NZ+1,THR=NEWL+12,SC=THR+12,SAT=SC+CB,TOPW=SAT+1,TOPC=TOPW+12*TOP,PW=TOPC+CB*TOP,PC=PW+12,DU=PC+CB,PRED=DU+12,BASIS=PRED+12,B=BASIS+144;
 auto compare=[&](U a,U b,int n=12){w.zero(GT);for(int k=0;k<n;k++){w.cx(a+k,b+k);w.cx(a+k,GT);w.clearif(GT,b+k);w.cx(a+k,GT);w.cx(a+k,b+k);}};
 auto exchange=[&](int i,int j){U a=WORD+12*i,b=WORD+12*j;w.zero(GT);for(int k=0;k<12;k++){w.cx(a+k,b+k);w.cx(a+k,GT);w.clearif(GT,b+k);w.cx(a+k,GT);}w.push(GT);w.add(b,a);w.pop();w.add(a,b);};
 function<void(int,int,int)> merge=[&](int first,int n,int gap){int step=2*gap;if(step==n)exchange(first,first+gap);else{merge(first,n,step);merge(first+gap,n,step);for(int i=first+gap;i<first+n-gap;i+=step)exchange(i,i+gap);}};
 function<void(int,int)> sort=[&](int first,int n){if(n>1){sort(first,n/2);sort(first+n/2,n/2);merge(first,n,1);}};
 auto equal=[&](U a,U b,U flag=0){if(!flag)flag=EQ;w.one(flag);for(int k=0;k<12;k++){w.cx(a+k,b+k);w.clearif(flag,b+k);w.cx(a+k,b+k);}};
 auto inc=[&](U x,int n=12){for(int i=0;i<n-1;i++)w.push(x+i);w.flip(x+n-1);for(int i=n-2;i>=0;i--){w.pop();w.flip(x+i);}};
 auto getword=[&](int i,U dst){if(i==N-1)w.clear(dst);else w.copy(NORMAL+12*i,dst);};
 // Compute support exactly in a Gray traversal of all field coefficients. Count
 // with carry-save popcount instead of a ripple increment for every row.
 U FLAGS=B;B+=N;U WORK=B;B+=12*N;U PREVL=B;B+=12;U PREVM=B;B+=12;for(int i=0;i<N;i++){if(i==N-1)w.clear(WORK+12*i);else w.copy(NORMAL+12*i,WORK+12*i);}w.clear(PREVL);w.clear(PREVM);array<int,4096> lut;lut.fill(-1);for(int i=0;i<N;i++)lut[C[i]]=i;
 auto count_support=[&](U l,U m){w.copy(l,PRED);w.add(PREVL,PRED);w.copy(m,BASIS);w.add(PREVM,BASIS);for(int k=1;k<12;k++){w.clear(BASIS+12*k);w.fmadd(BASIS+12*(k-1),BASIS+12*k,2);}
 for(int v=0;v<4096;v++){if(v)w.add(BASIS+12*__builtin_ctz((unsigned)v),PRED);int i=lut[v^(v>>1)];if(i<0)continue;U f=FLAGS+i;w.one(f);U b=WORK+12*i;for(int k=0;k<12;k++){w.cx(PRED+k,b+k);w.clearif(f,b+k);}}
 array<vector<U>,13> bins;for(int i=0;i<N;i++)bins[0].push_back(FLAGS+i);for(int k=0;k<12;k++){auto &b=bins[k];while(b.size()>=3){U a=b.back();b.pop_back();U d=b.back();b.pop_back();U c=b.back();b.pop_back();w.cx(a,d);w.cx(c,a);w.clearif(a,d);w.cx(c,a);w.cx(c,d);b.push_back(d);bins[k+1].push_back(a);}if(b.size()==2){U a=b.back();b.pop_back();U d=b.back();b.pop_back();w.cx(a,d);w.clearif(a,d);bins[k+1].push_back(a);b.push_back(d);}w.zero(COUNT+k);if(!b.empty())w.cx(b[0],COUNT+k);}assert(bins[12].empty());w.copy(l,PREVL);w.copy(m,PREVM);};
 auto set1=[&](U b,int n){w.clear(b,n);w.one(b);};
 auto inc_sat=[&](){w.one(SAT);for(int k=0;k<CB;k++){w.clearif(SAT,(SC+k)|0x80000000u);}w.flip(SAT);w.push(SAT);inc(SC,CB);w.pop();};
 auto insert=[&](U a){w.zero(NZ);for(int k=0;k<12;k++)w.setif(NZ,a+k);w.push(NZ);w.copy(a,PW);w.copy(SC,PC,CB);for(int j=0;j<TOP;j++){U u=PC,v=TOPC+CB*j;compare(u,v,CB);w.push(GT);for(int k=0;k<CB;k++){w.cx(u+k,v+k);w.cx(v+k,u+k);w.cx(u+k,v+k);}for(int k=0;k<12;k++){U x=PW+k,y=TOPW+12*j+k;w.cx(x,y);w.cx(y,x);w.cx(x,y);}w.pop();}w.pop();};
 count_support(OL,OM);w.copy(COUNT,OB);
 auto search=[&](int anchor,int serial){L start=w.ops.size();if(anchor<0){w.copy(OL,NU);w.fmadd(OM,NU,K);}else getword(anchor,NU);
 vector<int> ids;ids.reserve(N);for(int i=0;i<N;i++)if(i!=anchor)ids.push_back(i);int n=ids.size();for(int j=0;j<SAMPLE;j++){int i=ids[(j*n/SAMPLE+(serial*137)%n)%n];getword(i,DIFF);w.add(NU,DIFF);U dst=WORD+12*j;w.clear(dst);w.fmadd(DIFF,dst,inv(C[i]^(anchor<0?K:C[anchor])));}sort(0,SAMPLE);w.clear(TOPW,12*TOP+CB*TOP);set1(SC,CB);
 for(int j=1;j<SAMPLE;j++){U a=WORD+12*(j-1),b=WORD+12*j;equal(a,b);w.push(EQ);inc_sat();w.pop();w.flip(EQ);w.push(EQ);insert(a);set1(SC,CB);w.pop();}insert(WORD+12*(SAMPLE-1));
 for(int j=0;j<TOP;j++){U slope=TOPW+12*j;w.zero(NZ);for(int k=0;k<12;k++)w.setif(NZ,slope+k);w.push(NZ);w.copy(NU,NEWL);w.fmadd(slope,NEWL,anchor<0?K:C[anchor]);count_support(NEWL,slope);w.copy(OB,THR);if(anchor>=0)inc(THR);compare(COUNT,THR);w.push(GT);w.copy(COUNT,OB);w.copy(slope,OM);w.copy(NEWL,OL);w.pop();w.pop();}
 cerr<<"anchor "<<anchor<<" ops "<<w.ops.size()-start<<"\n";};
 search(-1,0);for(int i=0;i<NA;i++)search(indices[i],i+1);
 // Exact phase-gauge invariant nu, all rows divided into four fixed blocks.
 // The block plurality is merely candidate generation; actual admission uses
 // the exact count over all 4025 rows, and does not change nu.
 L start=w.ops.size();w.copy(OL,NU);w.fmadd(OM,NU,K);
 for(int i=0;i<N;i++){getword(i,DIFF);w.add(NU,DIFF);U dst=WORD+12*i;w.clear(dst);w.fmadd(DIFF,dst,inv(C[i]^K));}for(int i=N;i<4096;i++)w.clear(WORD+12*i);
 U RUN=B;B+=CB;U BC=B;B+=CB;U WIN=B;B+=12;
 for(int block=0;block<3;block++){
  sort(block*1024,1024);w.clear(BC,CB);w.clear(WIN);set1(RUN,CB);
  auto admit=[&](U a){w.zero(NZ);for(int k=0;k<12;k++)w.setif(NZ,a+k);w.push(NZ);compare(RUN,BC,CB);w.push(GT);w.copy(RUN,BC,CB);w.copy(a,WIN);w.pop();w.pop();};
  for(int j=block*1024+1;j<(block+1)*1024;j++){U a=WORD+12*(j-1),b=WORD+12*j;equal(a,b);w.push(EQ);w.copy(RUN,SC,CB);inc_sat();w.copy(SC,RUN,CB);w.pop();w.flip(EQ);w.push(EQ);admit(a);set1(RUN,CB);w.pop();}admit(WORD+12*((block+1)*1024-1));
  w.zero(NZ);for(int k=0;k<12;k++)w.setif(NZ,WIN+k);w.push(NZ);w.copy(NU,NEWL);w.fmadd(WIN,NEWL,K);count_support(NEWL,WIN);compare(COUNT,OB);w.push(GT);w.copy(COUNT,OB);w.copy(WIN,OM);w.copy(NEWL,OL);w.pop();w.pop();
 }
 cerr<<"full orbit blocked search ops "<<w.ops.size()-start<<"\n";
 for(U b=WORD;b<B;b++)w.zero(b);cerr<<"CANDIDATE_OPS "<<r.counts[0]+w.ops.size()<<"\n";if(r.counts[0]+w.ops.size()>499000000)return 3;w.write(r,argv[3],B);
}
