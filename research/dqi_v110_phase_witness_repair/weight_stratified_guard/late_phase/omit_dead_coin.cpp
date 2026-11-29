#include "native.hpp"
int main(int argc,char**argv){
 if(argc!=2)return 2;Reader r(argv[1]);
 map<L,U> picks={{437139154,596},{437159023,436}};
 for(L i=0;i<=picks.rbegin()->first;i++){
    auto g=r.read(i);
    if(!picks.count(i))continue;
    assert(g.op==80&&g.a==picks[i]&&g.bit==49140);
    ofstream out("dead_coin_"+to_string(i)+".patch");
    out<<i<<" "<<i+1<<" 2 "<<r.B<<"\n";
    out<<"18 "<<g.a<<" 0 0 0 0\n";
    out<<"64 0 0 0 "<<g.bit<<" 0\n";
 }
}
