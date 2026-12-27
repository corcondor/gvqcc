
#include "kmb.hpp"
#include <bits/stdc++.h>
using namespace std;
using B=bitset<99>;
int main(int argc,char**argv){
 KMB t(argv[1]);ifstream f(argv[2]);vector<pair<U,U>> sites;U a,b;
 while(f>>a>>b)sites.emplace_back(a,b);
 array<B,900>d{};B bad,ever;int idx=0,n=0,h=0,k=0,total=0,blocks=0,full=0;
 bool active=false,building=false;
 auto close=[&](U i){B live;for(auto&x:d)live|=x;B can=ever&~live&~bad;
 total+=can.count();blocks+=can.any();full+=can.all();
 if(can.any())cout<<"CANDIDATE "<<sites[idx].first<<" "<<sites[idx].second<<" "<<i<<" "<<h<<" "<<can.count()<<" "<<can.to_string()<<"\n";
 active=false;building=false;++idx;};
 for(U i=0;i<t.N;i++){
   Op o=t.next(i);if(idx>=sites.size())continue;
   if(i==sites[idx].first){for(auto&x:d)x.reset();bad.reset();ever.reset();n=h=k=0;building=true;}
   if(building&&i==sites[idx].second){assert(n==99);building=false;active=true;}
   if(building){
       if(o.raw==33)d[o.b]^=d[o.a];
       else if(o.raw==34)swap(d[o.a],d[o.b]);
       else if(o.raw==49){bad|=d[o.a]|d[o.b];d[o.t].set(n++);}
       else assert(o.raw==17);
   }else if(active){
       if(o.paid()||o.code()==1||k++>=5000||(idx+1<sites.size()&&i>=sites[idx+1].first)
          ||(o.cond()&&(o.code()==17||o.code()==33||o.code()==34||o.code()==80))){close(i);if(idx<sites.size()&&i==sites[idx].first){for(auto&x:d)x.reset();bad.reset();ever.reset();n=h=k=0;building=true;if(o.raw==33)d[o.b]^=d[o.a];else if(o.raw==34)swap(d[o.a],d[o.b]);else if(o.raw==49)d[o.t].set(n++);else assert(o.raw==17);}}
       else if(o.code()==33)d[o.b]^=d[o.a];
       else if(o.code()==34)swap(d[o.a],d[o.b]);
       else if(o.code()==16)bad|=d[o.a];
       else if(o.code()==32)bad|=d[o.a]|d[o.b];
       else if(o.code()==80){ever|=d[o.a];d[o.a].reset();++h;}
       else if(o.code()==17||o.arity()==0){}
       else close(i);
   }
 }
 if(active)close(t.N);cout<<"sites "<<idx<<" candidate_blocks "<<blocks<<" fully_dead "<<full<<" candidate_products "<<total<<"\n";
}
