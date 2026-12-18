#include<bits/stdc++.h>
using namespace std;
using U=uint64_t;
int masks[128][128],len[128],ph[128],st[128];int pivots;
vector<int>T[128];long long maps=0,total=0,alive=0,checks=0;
struct D{int mask;char allow[128][8];};
D Ds[15];
vector<int>P;
U feature[128];
unsigned char sq[1<<21];long long hits=0;
int minrank=28;int rankfreq[29]{};
long long lifts=0,pass2=0,trial2=0;int lastmask;
// Check arbitrary quadratic output masks modulo P and the first extra output.
// feature = S[0..6] plus 21 pairs.  The next 8 columns are S*f and f.
void step2(U x){
 lifts++;
 int sel[7],ne=0;
 int free=127^(pivots|(1<<(31-__builtin_clz(lastmask))));
 for(int m=1;m<128;m++)if(!(m&~free))sel[ne++]=m;
 assert(ne==7);
 U M[128];unsigned b[128]{};
 for(int i=1;i<128;i++){
  int f=__builtin_parityll(feature[i]&x); M[i]=feature[i] | (U(f?(128+i):0)<<28);
  unsigned p=0,n=0;
  for(int k:T[i]){
   int a=0;for(int t:P)a=a*2+__builtin_parity(k&t);
   if(st[i]!=a||f!=__builtin_parity(k&lastmask))continue;
   unsigned v=0;for(int j=0;j<7;j++)v|=__builtin_parity(sel[j]&k)<<j;
   p|=v;n|=(~v)&127;
  }
  if((n|p)!=127)return;
  b[i]=(p<<7)|(n&p);
 }
 for(int j=0;j<7;j++){
  U E[37]{};bool ok=true;trial2++;
  for(int k=1;k<128;k++)if(!(b[k]>>j&1)){
   U w=M[k]|(U((b[k]>>(7+j))&1)<<36);
   while(w){
    int a=__builtin_ctzll(w);
    if(a==36){ok=false;break;}
    if(!E[a]){E[a]=w;break;}
    w^=E[a];
   }
   if(!ok)break;
  }
  if(ok)pass2++;
 }
}
// Back substitute the 7 free affine coefficients of the first output.
void emit1(int j,U x,U* low){
 if(j<0){step2(x);return;}
 if(!low[j]){emit1(j-1,x,low);emit1(j-1,x^(1ull<<j),low);}
 else emit1(j-1,x^(U(__builtin_parityll(x&low[j]))<<j),low);
}

// Enumerate quadratic parts, retaining those equal to one AND up to affine terms.
void dfs(int i,U x,U *low){
 if(i<7){if(sq[(x>>7)&((1<<21)-1)]){hits++;emit1(6,x,low);}return;}
 if(!low[i]){dfs(i-1,x,low);dfs(i-1,x^(1ull<<i),low);}
 else dfs(i-1,x^(U(__builtin_parityll(x&low[i]))<<i),low);
}
// P is a 3-plane with a fixed linear map S -> st[S]. For each of 15
// complementary directions impose its forced values, if any.
void complete(){
 maps++;
 for(auto&d:Ds){
  checks++;
  U low[29]={};int rank=0;bool ok=1;
  for(int i=1;i<128;i++){
   int b=d.allow[i][st[i]];
   if(b==3)continue;
   U w=feature[i];
   w|=U(b>>1)<<28;
   while(w){
    int j=__builtin_ctzll(w);
    if(j==28){ok=0;break;}
    if(!low[j]){low[j]=w;rank++;break;}
    w^=low[j];
   }
   if(!ok)break;
  }
  if(ok){
   alive++;rankfreq[rank]++;minrank=min(minrank,rank);
   lastmask=d.mask;dfs(27,1ull<<28,low);
   if(alive<=12){cout<<"target "<<d.mask<<" rank "<<rank<<" P ";for(int p:P)cout<<p<<" ";cout<<endl;}
  }
 }
}
void findmap(int n){
 if(n==128){complete();return;}
 for(int j=0;j<len[n];j++){
  int t=masks[n][j];bool ok=1;
  for(int i=0;i<n;i++){
   st[n+i]=st[i]^t;
   if(!(ph[n+i]>>st[n+i]&1)){ok=0;break;}
  }
  if(ok)findmap(2*n);
 }
}
void check(){
 total++;
 memset(Ds,0,sizeof Ds);
 int z=0;
 for(int l=1;l<128;l++)if(!(pivots&l))Ds[z++].mask=l;
 for(int m=0;m<128;m++){
  ph[m]=0;len[m]=0;
  for(int x:T[m]){
   int w=0;for(int z:P)w=w*2+__builtin_parity(x&z);
   if(!(ph[m]>>w&1))masks[m][len[m]++]=w;
   ph[m]|=1<<w;
   for(auto&d:Ds)d.allow[m][w]|=1<<__builtin_parity(x&d.mask);
  }
 }
 findmap(1);
}
void walk(int back,int pivot){
 if(P.size()==3){pivots=back;check();return;}
 for(int lead=pivot;lead<7;lead++){
  if(7-lead<3-int(P.size()))continue;
  for(int v=(1<<lead);v<(2<<lead);v++){
   if(v&back)continue;
   P.push_back(v);
   walk(back|(1<<lead),lead+1);
   P.pop_back();
  }
 }
}
int main(){
 for(int i=0;i<128;i++){int n;cin>>n;while(n--){int m;cin>>m;T[i].push_back(m);}}
 assert(T[0].size()==1 && T[0][0]==0);
 for(int i=1;i<128;i++){
   U w=i;
   int n=7;
   for(int j=0;j<7;j++)for(int k=0;k<j;k++,n++)if((i>>j&1)&&(i>>k&1))w|=1ull<<n;
feature[i]=w;}
 for(int i=1;i<128;i++)for(int j=i+1;j<128;j++){
  int mask=0,o=0;for(int k=0;k<7;k++)for(int l=0;l<k;l++,o++)
   mask|=(((i>>k)&(j>>l)^(i>>l)&(j>>k))&1)<<o;
  sq[mask]=1;
 }
 walk(0,0);
 for(int i=0;i<=28;i++)if(rankfreq[i])cout<<i<<" : "<<rankfreq[i]<<endl;
 cout<<"lifts "<<lifts<<" trial2 "<<trial2<<" pass2 "<<pass2<<endl;cout<<"hits "<<hits<<endl;
 cout<<"total "<<total<<" maps "<<maps<<" checks "<<checks<<" alive "<<alive<<" clock "<<clock()/1e6<<endl;
 assert(total==11811 && maps==260698 && checks==3910470 && lifts==59903 && trial2==419321 && pass2==0);
}
