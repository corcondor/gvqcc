#include <iostream>
#include <algorithm>
using namespace std;
int T[128][64],u[64];
int main(){int d,k;while(cin>>d>>k){
 for(int i=0;i<=k;i++)for(int j=0;j<d;j++)cin>>T[i][j];
 int ans=99,count=0,first=-1;
 copy(T[0],T[0]+d,u);
 for(int b=0;b<(1<<k);b++){
  if(b){int i=__builtin_ctz(b);for(int j=0;j<d;j++)u[j]^=T[i+1][j];}
  int B[64]={},r=0;
  for(int j=0;j<d&&r<=ans;j++){
   int x=u[j];
   while(x){int c=__builtin_ctz(x);
   if(B[c])x^=B[c];else{B[c]=x;r++;break;}}
  }
  if(r<ans){ans=r;count=1;first=b^(b>>1);}else if(r==ans)count++;
 }
 cout<<ans<<" "<<count<<" "<<first<<endl;
}}
