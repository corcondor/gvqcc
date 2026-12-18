#include<bits/stdc++.h>
using namespace std;
using U=uint64_t;
struct W{U x[5]; int bit(){for(int i=0;i<5;i++)if(x[i])return i*64+__builtin_ctzll(x[i]);return -1;}void axpy(const W&b){for(int i=0;i<5;i++)x[i]^=b.x[i];}};
int k,r,m,Y[76]; W E[76][25]; vector<int> all;
int main(int argc,char**argv){
 mt19937 rng(atoi(argv[1]));int budget=atoi(argv[2]);cin>>k>>r>>m;
 for(int i=0;i<4*k;i++){cin>>Y[i];if(i%4==0)all.push_back(i/4);for(int j=0;j<r;j++)for(auto &x:E[i][j].x)cin>>x;}
 long long pairs=0;int stage=0;
 for(int iter=1;iter<=budget;iter++){
  if(all.size()<12)break;
  all.clear();for(int j=0;j<k;j++)all.push_back(j);shuffle(all.begin(),all.end(),rng);vector<int>copy=all;all.clear();for(int i=0;i<10;i++)all.push_back(4*copy[i]+rng()%4);for(int i=10;i<k;i++)for(int t=0;t<4;t++)all.push_back(4*copy[i]+t);W B[300]={};bool used[300]={};bool bad=false;
  for(int t=0;t<10;t++)for(int j=0;j<r;j++){W a=E[all[t]][j];while(true){int p=a.bit();if(p<0)break;if(p==m){bad=true;break;}if(!used[p]){B[p]=a;used[p]=true;break;}a.axpy(B[p]);}}
  if(bad)continue;
  U D[300]={};int d=0;
  for(int i=m;i>=0;i--){
   if(!used[i]){D[i]=1ull<<d++;continue;}
   D[i]=0;
   for(int j=0;j<5;j++)for(U v=B[i].x[j];v;v&=v-1){
    int h=j*64+__builtin_ctzll(v);if(h>i)D[i]^=D[h];
   }
  }
  assert(d<=64);
  U table[38][256];for(int j=0;j*8<=m;j++){table[j][0]=0;for(int h=1;h<256;h++)table[j][h]=table[j][h&(h-1)]^D[8*j+__builtin_ctz(h)];}
  U R[76][25];for(int i=10;i<int(all.size());i++)for(int j=0;j<r;j++){
   U z=0;auto b=(unsigned char*)E[all[i]][j].x;for(int h=0;h*8<=m;h++)z^=table[h][b[h]];R[i][j]=z;
  }
  bool found=false;
  for(int i=10;i<int(all.size())-1&&!found;i++){
   U A[64]={};bad=false;
   for(int h=0;h<r;h++){U z=R[i][h];while(z>1){int t=63-__builtin_clzll(z);if(!A[t]){A[t]=z;break;}z^=A[t];}if(z==1){bad=true;break;}}
   if(bad)continue;
   for(int j=i+1;j<int(all.size());j++){
    if(all[i]/4==all[j]/4)continue;U L[64];memcpy(L,A,d*sizeof(U));bad=false;pairs++;
    for(int h=0;h<r;h++){U z=R[j][h];while(z>1){int t=63-__builtin_clzll(z);if(!L[t]){L[t]=z;break;}z^=L[t];}if(z==1){bad=true;break;}}
    if(!bad){for(int h=0;h<10;h++)cout<<Y[all[h]]<<" ";cout<<Y[all[i]]<<" "<<Y[all[j]]<<endl;
      all.erase(all.begin()+j);all.erase(all.begin()+i);all.erase(all.begin(),all.begin()+10);found=true;stage++;break;}
   }
  }
  if(found)break;
 }
 cerr<<stage<<" groups of 12, "<<all.size()<<" left, "<<pairs<<" pair checks, "<<double(clock())/CLOCKS_PER_SEC<<"s"<<endl;
}
