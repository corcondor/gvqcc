#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
const int T=1<<23;
U tab[T],P[14][14];uint32_t sol[T];
inline int find2(U x){
 int p=(x*0x9e3779b97f4a7c15ULL)>>(64-23);
 while(tab[p] && tab[p]!=x)p=(p+1)&(T-1);
 return p;
}
vector<U> all;
int main(){
 for(auto &a:P)for(auto &b:a)cin>>hex>>b;
 U line[14]={};
 for(int i=1;i<16384;i++){
   int a=i^(i>>1);for(int b=0;b<14;b++)line[b]^=P[__builtin_ctz(i)][b];
   U q=0;
   for(int j=1;j<16384;j++){
     q^=line[__builtin_ctz(j)];int b=j^(j>>1);
     if((q&15)||!q||b<=a||(a^b)<=b)continue;
     int h=find2(q);
     if(!tab[h]){all.push_back(q);tab[h]=q;sol[h]=((a<<1)<<16)|(b<<1);}
   }
 }
 cerr<<"products "<<all.size()<<"\n";
 mt19937_64 gen(836);shuffle(all.begin(),all.end(),gen);
 int n;
 while(cin>>dec>>n){
   vector<U> v(n);for(auto &x:v)cin>>hex>>x;
   vector<U> prior={0};vector<int> used;
   int done=0;
   for(int step=0;step<3;step++){
     bool found=false;
     for(int j=0;j<n&&!found;j++){
      if(find(prior.begin(),prior.end(),v[j])!=prior.end())continue;
      for(U x:prior){
       U t=x^v[j];
       for(U z:all){
        int h=find2(t^z);
        if(tab[h]){
         int h2=find2(z);
         used.push_back(sol[h]);used.push_back(sol[h2]);
         size_t s=prior.size();
         for(int r=0;r<s;r++)prior.push_back(prior[r]^tab[h]);
         for(int r=0;r<s*2;r++)prior.push_back(prior[r]^z);
         found=true;done++;break;
        }
       }
       if(found)break;
      }
     }
     if(!found)break;
   }
   cout<<dec<<done;for(int x:used)cout<<" "<<(x>>16)<<" "<<(x&65535);cout<<endl;
 }
}
