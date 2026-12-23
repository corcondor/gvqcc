#include<bits/stdc++.h>
using namespace std;
using W=uint64_t;
W M[31][2],cnt[40];
struct Basis {
  W p[38]={};int d=0;
  void insert(W v){
     while(v){
        int t=__builtin_ctzll(v);
        if(!p[t]){p[t]=v;++d;return;}
        v^=p[t];
     }
  }
};
unsigned choose(int n,int r){
  if(n<r||r<0)return 0;
  uint64_t c=1;
  for(int i=1;i<=r;i++)c=c*(n-i+1)/i;
  return c;
}
void rec(int at,int keep,W mask,Basis &b){
  if(b.d==38){cnt[0]+=choose(31-at,keep);return;}
  if(at==31){
    int gap=38-b.d;
    ++cnt[gap];
    if(gap>=2)cout<<gap<<" "<<mask<<"\n";
    return;
  }
  if(keep)rec(at+1,keep-1,mask|(1ULL<<at),b);
  if(31-at>keep){
    Basis c=b;
    c.insert(M[at][0]);c.insert(M[at][1]);
    rec(at+1,keep,mask,c);
  }
}
int main(){
  for(auto& a:M)cin>>a[0]>>a[1];assert(cin);
  Basis b; rec(0,8,0,b);
  unsigned sum=0;
  for(int i=0;i<39;i++)if(cnt[i]){cerr<<i<<" "<<cnt[i]<<"\n";sum+=cnt[i];}
  assert(sum==choose(31,8));
}
