#include <bits/stdc++.h>
using namespace std;
using U=uint32_t;
int n,r;
U Q[26][26],A[76][26],R[76];
U rng=0x2935bbbb;
U rand1(){rng^=rng<<13;rng^=rng>>17;rng^=rng<<5;return rng;}
int main(int argc,char**argv){
 cin>>n>>r;int d=1<<n,m=1<<r;
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)cin>>Q[i][j];
 for(int i=0;i<76;i++){
  cin>>R[i];for(int j=0;j<n;j++)cin>>A[i][j];
 }
 vector<U>T(d);
 for(int i=1;i<d;i++){
  int j=__builtin_ctz(i);U u=i&(i-1),s=T[u];for(U v=u;v;v&=v-1)s^=Q[j][__builtin_ctz(v)];T[i]=s;
 }
 const int b=11;
 auto gen=[&](int i,auto fn){
  U L[1<<b],H[1<<14];L[0]=R[i];H[0]=0;
  for(int u=1;u<(1<<b);u++)L[u]=L[u&(u-1)]^A[i][__builtin_ctz(u)];
  for(int u=1;u<(d>>b);u++)H[u]=H[u&(u-1)]^A[i][b+__builtin_ctz(u)];
  for(int hi=0;hi<d;hi+=1<<b){
   U h=H[hi>>b];
   for(int low=0;low<(1<<b);low++){
    int z=hi+low; fn(T[z]^h^L[low],z);
   }
  }
 };
 vector<U> f;
 int lim=(argc>1)?atoi(argv[1]):40;
 if(lim<=0){for(int i=2;i<argc;i++)f.push_back(atoi(argv[i]));if(f.empty())f={0};}
 else {
  int shift=7;
  int max1=m>>shift;
  vector<uint8_t> total(max1),cnt(max1),seen(max1,255);
  for(int i=0;i<76;i++)gen(i,[&](int a,int z){if(a>=max1)return;total[a]++;cnt[a]+=seen[a]!=i;seen[a]=i;});
  vector<pair<int,int>>scores;
  for(int j=0;j<max1;j++)scores.push_back({int(total[j])+int(cnt[j])*2,j});
  sort(scores.rbegin(),scores.rend());
  for(int i=0;i<lim;i++){
   int j=scores[i].second;cerr<<j<<" distinct="<<int(cnt[j])<<" total="<<int(total[j])<<"\n";f.push_back(j);
  }
 }
 for(int i=0;i<int(f.size());i++)cout<<i<<" "<<f[i]<<"\n";
 cout<<"-1 -1\n";
 vector<int> ix(m>>7,-1);for(int i=0;i<(int)f.size();i++)ix[f[i]]=i;
 if(f.size()==1){
  for(int i=0;i<76;i++)gen(i,[&](int a,int z){if(!a&&f[0]==0)cout<<0<<" "<<i<<" "<<z<<"\n";else if(a&&unsigned(a)==f[0])cout<<0<<" "<<i<<" "<<z<<"\n";});
 }else for(int i=0;i<76;i++)gen(i,[&](int a,int z){if(a<int(ix.size())&&ix[a]>=0)cout<<ix[a]<<" "<<i<<" "<<z<<"\n";});
 cerr<<"completed n="<<n<<" r="<<r<<" clock="<<clock()<<"\n";
}
