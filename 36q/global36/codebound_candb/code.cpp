#include <bits/stdc++.h>
using namespace std;
int P,L,R[32][32]; vector<int> ord; int c[32]; long nodes=0; int found=0;
vector<vector<int>> byw; // values sorted
bool dfs(int k,int maxbit){ // symmetry: values may only use coords <= maxbit+1 freshly (coordinate canonical, weak)
  nodes++; if(k==(int)ord.size()){found++; return true;}
  int p=ord[k];
  for(int v=0; v<(1<<L); v++){
    // canonical: v's set bits above maxbit must be contiguous starting at maxbit+1
    int hi=v>>(maxbit+1); if(hi & (hi+1)) continue;
    bool ok=true; for(int j=0;j<k;j++){int q=ord[j]; if(__builtin_popcount(v^c[q])<R[p][q]){ok=false;break;}}
    if(!ok) continue; c[p]=v; int nm=maxbit+__builtin_popcount(hi);
    if(dfs(k+1,nm)) return true;
  } return false;}
int main(int argc,char**argv){L=atoi(argv[1]); cin>>P; for(int i=0;i<P;i++)for(int j=0;j<P;j++)cin>>R[i][j];
 vector<int> idx(P); iota(idx.begin(),idx.end(),0); sort(idx.begin(),idx.end(),[&](int a,int b){int sa=0,sb=0;for(int j=0;j<P;j++){sa+=R[a][j];sb+=R[b][j];}return sa>sb;});
 ord=idx; c[ord[0]]=0; ord.erase(ord.begin()); // first fixed 0
 vector<int> o2={idx[0]}; o2.insert(o2.end(),ord.begin(),ord.end()); ord=o2;
 // dfs from k=1 with ord[0] fixed
 int k0=1; bool r=false;
 { // inline: start
   function<bool(int,int)> go=[&](int k,int mb){return dfs(k,mb);} ; r=go(k0,-1);}
 printf("L=%d feasible=%d nodes=%ld\n",L,(int)r,nodes); if(r){for(int p=0;p<P;p++){for(int b=0;b<L;b++)printf("%d",c[p]>>b&1);printf(" ");}printf("\n");}}
