#include <bits/stdc++.h>
#include <omp.h>
using namespace std;using U=uint64_t;using I=int;
const __uint128_t F=(__uint128_t(0x5fa07e85e85e0785ULL)<<64)|0xe1e1e1871c719cccULL;
inline int high(U v){return 63-__builtin_clzll(v);}
struct G{
 U row[64]={};
 void add(U v){while(v){int k=high(v);if(!row[k]){row[k]=v;break;}v^=row[k];}}
 bool test(U v)const{while(v){if(!row[high(v)])return false;v^=row[high(v)];}return true;}
 U red(U v)const{U r=0;while(v){int k=high(v);if(row[k])v^=row[k];else{U m=1ULL<<k;r|=m;v^=m;}}return r;}
};
U X[6];
struct Row{int d;U g[5];};
long long tested=0,got=0,sol=0;
void solve(Row rec){
 int d=rec.d;
 int k=high(d);U target=0,D=0;
 for(int j=0;j<64;j++){int x=j+(j&~((1<<k)-1));target|=U(F>>x&1)<<j;D|=U((F>>x^F>>(x^d))&1)<<j;}
 U A[11];copy(X,X+6,A);copy(rec.g,rec.g+4,A+6);A[10]=D;
 G B;B.add(-1);B.add(D);for(U u:A){B.add(u);B.add(u&D);}
 U V[1024]={};
 for(int j=1;j<1024;j++)V[j]=V[j&(j-1)]^A[__builtin_ctz(j)];
 long long cnt=0,good=0,found=0;
 auto fit=[&](U m){
  G b;b.add(m);for(int i=0;i<10;i++)b.add(A[i]&m);
  return b.test(target&m);
 };
 for(int v=1;v<1024;v++){
  int x=fit(~V[v]&D)+2*fit(V[v]&D);
  if(!x)continue;
  int y=fit(~V[v]&~D)+2*fit(V[v]&~D);
  if(!y)continue;
  for(int s=0;s<4;s++)if((x>>(s&1)&1)&&(y>>(s>>1)&1)){
   int e=v|((s>>1^s)&1)<<10|(s>>1)<<11;
   U z=V[v]^(e&1024?D:0)^-(U)(e>>11);
   cnt++;
   int masks[10];for(int i=0,j=0;i<11;i++)if(i!=high(v))masks[j++]=1<<i;
   G C=B;for(U a:A)C.add(z&a);U T=C.red(target);
   U R[10][10]={};
   G H;
   for(int i=0;i<10;i++)for(int j=i+1;j<10;j++){
    U u=C.red(z&A[__builtin_ctz(masks[i])]&A[__builtin_ctz(masks[j])]);H.add(u);
    R[j][i]=R[i][j]=u;
   }
   if(!H.test(T))continue;
   good++;
   auto encode=[&](int a){int r=0;while(a){r^=masks[__builtin_ctz(a)];a&=a-1;}return r;};
   auto emit=[&](int a,int b){
    int i=encode(a),j=encode(b);
    U m=V[i&1023]^(i&1024?D:0),n=V[j&1023]^(j&1024?D:0);
    if(!C.test((m&n&z)^target))abort();
    #pragma omp critical
    {
      cout<<d;for(int z=0;z<4;z++)cout<<" "<<rec.g[z];cout<<" "<<D<<" "<<i<<" "<<j<<" "<<e<<" 0 1"<<endl;
    }
    found++;
   };
   U p[10]={};
   for(int a=1;a<512;a++){
    int i=__builtin_ctz(a);
    for(int j=0;j<10;j++)p[j]^=R[i][j];
    int b=a^(a>>1);
    G L;
    for(int j=0;j<10;j++)if(j!=high(b))L.add(p[j]);
    if(!L.test(T))continue;
    U z=0;for(int c=1;c<1024;c++){
      z^=p[__builtin_ctz(c)]; int w=c^(c>>1);
      if(z==T && w>b && (w^b)>w)emit(b,w);
    }
   }
  }
 }
 #pragma omp atomic
 tested+=cnt;
 #pragma omp atomic
 got+=good;
 #pragma omp atomic
 sol+=found;
}
int main(){
 for(int i=0;i<6;i++)for(int j=0;j<64;j++)X[i]|=U(j>>i&1)<<j;
 Row r;vector<Row>jobs;
 while(cin>>r.d){for(auto &g:r.g)cin>>g;jobs.push_back(r);}
 double t=omp_get_wtime();
 #pragma omp parallel for schedule(dynamic,32)
 for(int i=0;i<(int)jobs.size();i++){
  solve(jobs[i]);if(i%2000==0)cerr<<i<<" "<<tested<<" "<<got<<" "<<sol<<" "<<omp_get_wtime()-t<<endl;
 }
 cerr<<"end "<<jobs.size()<<" "<<tested<<" "<<got<<" "<<sol<<" "<<omp_get_wtime()-t<<endl;
}
