// SPDX-License-Identifier: Apache-2.0
// Structured exact rank search, over actual 24-dimensional physical tensors.
// Every accepted decomposition is independently coefficient-verified in Python.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <unordered_map>
#include <vector>
using namespace std;
using V=array<uint32_t,3>;
static bool zero(const V&v){return !v[0]||!v[1]||!v[2];}
static void reduce(vector<V>&v){
 bool again=true;while(again){again=false;
  for(size_t i=0;i<v.size()&&!again;i++)for(size_t j=i+1;j<v.size();j++){
   int same=0,d=0;for(int k=0;k<3;k++){if(v[i][k]==v[j][k])same++;else d=k;}
   if(same>=2){if(same==3)v[i]={0,0,0};else v[i][d]^=v[j][d];
    v.erase(v.begin()+j);if(zero(v[i]))v.erase(v.begin()+i);again=true;break;}
  }
 }
}
int main(int ac,char**av){
 assert(ac==4);ifstream f(av[1]);ofstream out(av[2]);uint64_t budget=stoull(av[3]);
 int id,n;mt19937_64 rng(20261202580ULL);
 while(f>>id>>n){
  vector<V> src(n);for(auto&x:src)f>>x[0]>>x[1]>>x[2];assert(f.good()&&n>=2&&n<=128);
  vector<V> best=src,v=src;reduce(best);v=best;uint64_t flips=0,stale=0;
  for(uint64_t i=0;i<budget&&best.size()>1;i++){
   if(stale>=25000||v.size()>best.size()+2){v=best;stale=0;}
   int axis=rng()%3,b=(axis+1)%3,c=(axis+2)%3;
   int x=rng()%v.size(),y=-1;vector<int> peers;
   for(int j=0;j<(int)v.size();j++)if(j!=x&&v[j][axis]==v[x][axis])peers.push_back(j);
   if(peers.empty()){
    // Plus move: split a rank-one term into two, opening a path between
    // factor blocks. Choose the new factor from an existing term.
    if(i%16==0&&v.size()<best.size()+2){
     y=rng()%v.size();uint32_t d=v[y][axis];
     if(d&&d!=v[x][axis]){V w=v[x];v[x][axis]^=d;w[axis]=d;v.push_back(w);}
    }
    stale++;continue;
   }
   y=peers[rng()%peers.size()];if(rng()&1)swap(b,c);
   v[x][b]^=v[y][b];v[y][c]^=v[x][c]; // exact rank-preserving flip
   if(zero(v[x])||zero(v[y]))v.erase(remove_if(v.begin(),v.end(),zero),v.end());
   // Check all pairs affected by a flip, then reduce globally only on a hit.
   bool hit=false;for(int j=0;j<(int)v.size();j++){
    for(int k:{x,y})if(k<(int)v.size()&&k!=j){
     int s=0;for(int a=0;a<3;a++)s+=v[j][a]==v[k][a];if(s>=2)hit=true;
    }
   }
   if(hit)reduce(v);
   flips++;stale++;
   if(v.size()<best.size()){best=v;stale=0;cout<<"FLIP_GAIN "<<id<<" "<<n<<" -> "<<best.size()<<" iter "<<i<<"\n"<<flush;}
  }
  cout<<"FLIP_RESULT "<<id<<" old "<<n<<" best "<<best.size()<<" flips "<<flips<<"\n"<<flush;
  out<<id<<" "<<best.size()<<"\n";for(auto x:best)out<<x[0]<<" "<<x[1]<<" "<<x[2]<<"\n";out.flush();
 }
}
