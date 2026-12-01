#include <algorithm>
#include <array>
#include <bitset>
#include <iostream>
#include <vector>
using namespace std;
constexpr int N=4095;
struct Term{int step; vector<int> support;};
int main(){
 vector<Term> terms;
 for(int s=0;s<12;s++){
  bitset<N>b;for(int j=0;j<=35;j++)b.set((j*(1<<s))%N);
  Term t{1<<s,{}};for(int a=0;a<N;a++)if(b[a])t.support.push_back(a);terms.push_back(t);
  for(int u=s+1;u<12;u++)if((u-s)&1){
   bitset<N>b;for(int j=0;j<=35;j++)for(int l=0;l<=35;l++)b.set((j*(1<<s)+l*(1<<u))%N);
   Term t{((1<<s)+(1<<u))%N,{}};for(int a=0;a<N;a++)if(b[a])t.support.push_back(a);terms.push_back(t);
  }
 }
 vector<pair<int,int>> scores;int best=N;
 for(int k=0;k<N;k++){
  bitset<N>b;b.set(0);
  for(auto&t:terms){int d=t.step*k%N;for(int a:t.support){int i=a+d;if(i>=N)i-=N;b.set(i);}}
  int n=b.count();scores.push_back({n,k}); for(int h=1;h<N;h++)if(N%h==0&&h>=35){ int c=0; for(int j=0;j<h;j++){bool ok=true; for(int t=j;t<N;t+=h)if(b[(N-t)%N]){ok=false;break;} c+=ok;}if(c)cerr<<"coset "<<k<<" "<<h<<" "<<c<<"\n";}if(n<best){best=n;cerr<<"new best "<<k<<" "<<n<<"\n";}
 }
 sort(scores.begin(),scores.end());for(auto[n,k]:scores)cout<<k<<","<<n<<"\n";
}
