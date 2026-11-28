#include <bits/stdc++.h>
using namespace std;
constexpr int F=4096, N=4025, K=2131;
int times(int a,int b){int s=0;for(;b;b>>=1){if(b&1)s^=a;a<<=1;if(a&4096)a^=0x1053;}return s;}
int power(int a,int x){int z=1;for(;x;x>>=1,a=times(a,a))if(x&1)z=times(z,a);return z;}
int tr(int a){int z=0;for(int i=0;i<12;i++,a=times(a,a))z^=a;assert(z<2);return z;}
int main(int ac,char**av){
 assert(ac==4);array<int,F>d{},dec;dec.fill(-1);array<int,12>f{};for(int i=0;i<12;i++)f[i]=tr(1<<i);
 int mask=0;for(int i=0;i<12;i++)mask|=f[i]<<i;
 for(int u=0;u<F;u++){for(int i=0;i<12;i++)d[u]|=__builtin_parity(times(u,1<<i)&mask)<<i;
  assert(dec[d[u]]<0);dec[d[u]]=u;}
 for(int c=0;c<F;c++)for(int u=0;u<12;u++){int a=1<<u,w=0;for(int i=0;i<12;i++)w|=__builtin_parity(times(c,1<<i)&d[a])<<i;assert(w==d[times(a,c)]);}
 array<int,N>C;ifstream cf(av[1]);for(int &x:C)cf>>x;assert(cf&&C.back()==0&&set<int>(C.begin(),C.end()).size()==N);
 vector<vector<uint16_t>> prod(F,vector<uint16_t>(N));
 for(int m=1;m<F;m++)for(int i=0;i<N;i++)prod[m][i]=times(C[i],m);
 vector<int> anchors{-1};
 for(int degree:{3,4})for(int i=0;i<N;i++)if(power(C[i],1<<degree)==C[i] && (degree==3||power(C[i],8)!=C[i]))anchors.push_back(i);
 assert(anchors.size()==23);
 vector<array<int,N>> iv;for(int a:anchors){array<int,N> v{};for(int i=0;i<N;i++)if(a!=i)v[i]=power(C[i]^(a<0?K:C[a]),4094);iv.push_back(v);}
 int lmask[23],amask[23];ifstream sf(av[3]);for(int i=0;i<23;i++){int x,j;sf>>x>>lmask[i]>>amask[i]>>j;while(j--)sf>>x;assert(sf);}
 long long exactSum=0;
 ifstream in(av[2]);int lane,l,m;long long upperSum=0,anchorGain=0;int worst=0,n=0;
 cout<<"lane,initial,anchored22,optimal,additional_regular,optimal_slope,optimal_intercept\n";
 while(in>>lane>>l>>m){l=dec[l];m=dec[m];array<uint16_t,N> y{};for(auto &x:y){int a;in>>a;x=dec[a];} int packed;in>>packed;assert(in);
  array<unsigned char,F> bonus{};for(int la=0;la<F;la++){
   int aa=0;auto leaf=[&](int i){return ((packed>>i)&1)^__builtin_parity(lmask[i]&d[la])^__builtin_parity(amask[i]&aa);};
   for(int i=0;i<11;i++)if(leaf(2*i)&&leaf(2*i+1))aa|=1<<i;
   bonus[la]=1-leaf(22);
  }
  auto support=[&](int l,int m){int z=0;for(int i=0;i<N;i++)z+=((y[i]^prod[m][i])==l);return z;};
  int initial=support(l,m),cur=initial;
  for(unsigned a=0;a<anchors.size();a++){
   int anchor=anchors[a];int nu=anchor<0?(l^times(K,m)):y[anchor];int x=anchor<0?K:C[anchor];
   array<uint16_t,F>h{};for(int j=0;j<N;j++)if(j!=anchor)h[times(y[j]^nu,iv[a][j])]++;
   int best=cur,sm=0;
   for(int j=1;j<F;j++){int k=dec[j];int s=h[k]+(anchor>=0);if(s>best){best=s;sm=k;}}
   if(sm){l=nu^times(x,sm);m=sm;cur=best;assert(support(l,m)==cur);}
  }
  int best=cur,sm=m,sl=l,exactBest=cur+bonus[l];
  for(int k=1;k<F;k++){
   array<uint16_t,F> h{};auto v=prod[k].data();
   for(int i=0;i<N;i++)++h[y[i]^v[i]];
   for(int b=0;b<F;b++)exactBest=max(exactBest,int(h[b]+bonus[b]));
   auto it=max_element(h.begin(),h.end());if(*it>best){best=*it;sm=k;sl=it-h.begin();}
  }
  int z=best-cur;exactSum+=exactBest-cur-bonus[l];n++;upperSum+=z;anchorGain+=cur-initial;worst=max(worst,z);
  cout<<lane<<','<<initial<<','<<cur<<','<<best<<','<<z<<','<<sm<<','<<sl<<'\n';
 }
 cerr<<"active "<<n<<" anchor regular gain "<<anchorGain<<" unrestricted additional regular "<<upperSum<<" extra paid upper regular-only "<<11*upperSum<<" with 1 exceptional gain per active lane upper "<<11*(upperSum+n)<<" max lane "<<worst<<" exact 4026 objective delta "<<exactSum<<" paid oracle bound "<<11*exactSum<<'\n';
}
