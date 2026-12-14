#include <bits/stdc++.h>
using namespace std;
int main(){ vector<pair<int,int>> T; for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)T.push_back({a,b});
 // target: some 5-cycle rho; count words where subwords include all rho^k
 long found=0, best=0; int L=6;
 vector<int> w(L);
 long total=1; for(int i=0;i<L;i++) total*=10;
 for(long id=0; id<total; id++){ long t=id; for(int i=0;i<L;i++){w[i]=t%10;t/=10;}
   set<array<int,5>> S;
   for(int m=0;m<(1<<L);m++){ array<int,5> p={0,1,2,3,4}; for(int k=0;k<L;k++) if(m>>k&1) swap(p[T[w[k]].first],p[T[w[k]].second]); S.insert(p);}
   // check each 5-cycle in S: whether all its powers are in S
   for(auto& p: S){ // p is a candidate rho
     int c=0,x=0; do{x=p[x];c++;}while(x!=0); if(c!=5) continue;
     array<int,5> q=p; int ok=1; for(int k=2;k<=4;k++){ array<int,5> r; for(int i=0;i<5;i++) r[i]=p[q[i]]; q=r; if(!S.count(q)){ok=0;break;} }
     if(ok){found++; if(found<=3){for(int i=0;i<L;i++)printf("(%d%d)",T[w[i]].first,T[w[i]].second);printf("\n");} break;}
   }
 }
 printf("L=%d words with full C5: %ld of %ld\n",L,found,total);}
