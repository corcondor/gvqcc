#include "native.hpp"
#include <immintrin.h>
using V=uint64_t __attribute__((vector_size(64)));inline L pop(V v){return _mm512_reduce_add_epi64(_mm512_popcnt_epi64((__m512i)v));}
int mul(int a,int b){int z=0;while(b){if(b&1)z^=a;a<<=1;if(a&4096)a^=0x1053;b>>=1;}return z;}
int inverse(int x){assert(x);int r=1;for(int k=4094;k;k>>=1,x=mul(x,x))if(k&1)r=mul(r,x);return r;}
void bit(V&v,int l){v[l/64]|=1ull<<(l%64);}
struct Panel{vector<V> q,b;V want{};Panel(U Q,U B):q(Q),b(B){}};
Panel fixtures(Reader&r,L seed,int batch,int n){Panel p(r.Q,r.B);mt19937_64 rng(seed);int logs[4096]={};int a=1;for(int j=0;j<4095;j++){logs[a]=j;a=mul(a,2);}assert(a==1);
 for(int l=0;l<n;l++){
  array<int,35> x{},e{};array<int,4096> used{};int w=(batch*512+l)%36;int mode=(batch*512+l)/36%6;
  for(int i=0;i<35;i++){int y;do{y=1+rng()%4095;}while(used[y]);used[y]=1;x[i]=y;e[i]=i<w?1+rng()%4095:0;}
  shuffle(e.begin(),e.end(),rng);if(mode==4)for(int i=0;i<35;i++)if(e[i])e[i]=4095;
  int words[70];for(int i=0;i<17;i++){int u=x[2*i],v=x[2*i+1],f=e[2*i],g=e[2*i+1];words[4*i]=u^v;int z=mul(u,inverse(u^v));if(z&1)z^=1;words[4*i+1]=z;int h1=mul(f^g,inverse(u^v)),h0=f^mul(h1,u);words[4*i+2]=h0;words[4*i+3]=h1;}words[68]=x[34];words[69]=e[34];
  for(int i=0;i<70;i++)for(int k=0;k<12;k++)if(words[i]>>k&1)bit(p.q[12*i+k],l);
  for(int j=r.Q-50;j<r.Q;j++)if(rng()&1)bit(p.q[j],l);
  vector<int> mask(4095);if(mode==1)fill(mask.begin(),mask.end(),4095);else if(mode==2)mask[logs[x[rng()%35]]]=1<<(rng()%12);else if(mode>=3)for(int &m:mask)m=rng()%4096;
  int want=0;for(int i=0;i<35;i++)want^=__builtin_parity(e[i]&mask[logs[x[i]]]);if(want)bit(p.want,l);
  for(int i=0;i<4095;i++)for(int k=0;k<12;k++)if(mask[i]>>k&1)bit(p.b[12*i+k],l);
 }return p;}
struct Rec {L paid=0,ccx=0,ccz=0;array<L,5>errors{};array<L,6> modepaid{};};
Rec verify(Reader&r,Panel const&p,int n,L seed,int batch){array<V,6> modes{};for(int l=0;l<n;l++)bit(modes[((batch*512+l)/36)%6],l);vector<V>q=p.q,b=p.b,s;V ac{},phase{};for(int l=0;l<n;l++)bit(ac,l);s.push_back(ac);mt19937_64 rng(seed);r.reset();Rec out;
 for(L i=0;i<r.counts[0];i++){auto g=r.read(i);U a=g.a,d=g.b,t=g.t;int op=g.op&127;if(g.op==129){s.push_back(s.back()&((g.cond>>31)?~b[g.cond&0x7fffffff]:b[g.cond&0x7fffffff]));continue;}if(op==1){assert(s.size()>1);s.pop_back();continue;}V k=s.back();if(g.op&128)k&=(g.cond>>31)?~b[g.cond&0x7fffffff]:b[g.cond&0x7fffffff];V delta;
 switch(op){case 0:phase^=k;break;case 16:phase^=k&q[a];break;case 17:q[a]^=k;break;case 32:phase^=k&q[a]&q[d];break;case 33:q[d]^=k&q[a];break;case 34:delta=k&(q[a]^q[d]);q[a]^=delta;q[d]^=delta;break;case 48:phase^=k&q[a]&q[d]&q[t];out.ccz+=pop(k);for(int j=0;j<6;j++)out.modepaid[j]+=pop(k&modes[j]);break;case 49:q[t]^=k&q[a]&q[d];out.ccx+=pop(k);for(int j=0;j<6;j++)out.modepaid[j]+=pop(k&modes[j]);break;case 64:b[g.bit]&=~k;break;case 65:b[g.bit]|=k;break;case 66:b[g.bit]^=k;break;case 80:{V m;for(int j=0;j<8;j++)m[j]=rng();phase^=k&m&q[a];b[g.bit]=(b[g.bit]&~k)|(m&k);q[a]&=~k;break;}default:cerr<<"unknown "<<op<<endl;abort();}}
 assert(s.size()==1);for(int j=2;j<=9;j++)assert(r.idx[j]*4==r.P[j].len);V v{},work{},mask{},priv{};for(int j=0;j<840;j++)v|=q[j]^p.q[j];for(U j=840;j<r.Q;j++)work|=q[j]^p.q[j];for(int j=0;j<49140;j++)mask|=b[j]^p.b[j];for(U j=49140;j<r.B;j++)priv|=b[j];out.errors={pop(v&ac),pop(work&ac),pop(mask&ac),pop(priv&ac),pop((phase^p.want)&ac)};out.paid=out.ccx+out.ccz;return out;}
int main(int argc,char**argv){assert(argc==4);Reader r(argv[1]);int batches=stoi(argv[2]),repeats=stoi(argv[3]);L n=0,total=0,ccx=0,ccz=0;array<L,5>errors{};array<L,6> modepaid{},modecounts{};for(int batch=0;batch<batches;batch++){auto p=fixtures(r,0x4384421201ULL+batch*7907,batch,512);for(int j=0;j<repeats;j++){auto rec=verify(r,p,512,0x4c93001201ULL+7919*j+13331*batch,batch);for(int k=0;k<6;k++)modepaid[k]+=rec.modepaid[k];for(int l=0;l<512;l++)modecounts[((batch*512+l)/36)%6]++;n+=512;total+=rec.paid;ccx+=rec.ccx;ccz+=rec.ccz;for(int k=0;k<5;k++)errors[k]+=rec.errors[k];}}cout<<"{\"width\":"<<r.Q<<",\"ops\":"<<r.counts[0]<<",\"checks\":"<<n<<",\"input_cases\":"<<512*batches<<",\"measurement_seeds_per_panel\":"<<repeats<<",\"mean_paid\":"<<setprecision(12)<<double(total)/n<<",\"mean_ccx\":"<<double(ccx)/n<<",\"mean_ccz\":"<<double(ccz)/n<<",\"errors\":[";for(int k=0;k<5;k++)cout<<(k?",":"")<<errors[k];cout<<"],\"mode_counts\":[";for(int k=0;k<6;k++)cout<<(k?",":"")<<modecounts[k];cout<<"],\"mode_mean_paid\":[";for(int k=0;k<6;k++)cout<<(k?",":"")<<(double(modepaid[k])/modecounts[k]);cout<<"]}\n";return accumulate(errors.begin(),errors.end(),0ull)!=0;}
