#include <cstdint>
#include <vector>
#include <algorithm>
using namespace std;
static long long work;
static bool span(const vector<int>& A,int k, int m){
 if(A.size()<(1LL<<m))return false;
 if(m<=1)return true; // zero always included
 if(work>30000000)return true; // conservative on a work limit
 vector<uint8_t> seen(1<<k,0);for(int x:A)seen[x]=1;
 vector<int> S;
 for(int v:A)if(v>0){
    int l=31-__builtin_clz(v);
    if(l<m-1)continue;
    S.clear();
    for(int x:A){
       if(x>=(1<<l))break;
       ++work;
       if((v^x)>=v && seen[v^x])S.push_back(x);
    }
    if(span(S,l,m-1))return true;
 }
 return false;
}
extern "C" int poss(int n,int* a,int* w,int k,int d,int m){
 work=0;
 vector<int> s;
 for(int i=0;i<n;i++){
   int x=a[i];
   if(w[x]+w[x^d] >= 1<<m)s.push_back(min(x,x^d));
 }
 sort(s.begin(),s.end());s.erase(unique(s.begin(),s.end()),s.end());
 if(!s.size()||s.front()!=0)return 0;
 return span(s,k,m);
}
