// Scan portable HMR-only accumulated products. Early HMR is allowed
// only across no intervening RNG calls, no dest-bit observation and no
// target reads; each product becomes a CZ conditioned on the early coin.
// No reconstruction is attempted here.
#include "native.hpp"
struct Pending{L op=0,guard=0;size_t depth=0;};
int main(int argc,char**argv){
 if(argc!=2)return 2;
 Reader r(argv[1]);vector<vector<Pending>> products(r.Q);vector<L> lastBit(r.B),ancestors{0};
 L lastCoin=0,accepted=0,sites=0,origins=0;
 auto clear=[&](U i){products[i].clear();};
 for(L i=1;i<=r.counts[0];++i){
   const auto g=r.read(i-1);const auto t=g.op&127;
   if(g.op&128)lastBit[g.cond&0x7fffffff]=i;
   if(g.op==129){ancestors.push_back(i);continue;}
   if(g.op==1){assert(ancestors.size()>1);ancestors.pop_back();continue;}
   switch(t){
    case 49:
        clear(g.a);clear(g.b);
        if(g.op==49&&g.a!=g.b&&g.t!=g.a&&g.t!=g.b){
          auto&v=products[g.t];
          if(!v.empty() && (v.back().op<=lastCoin||v.back().guard!=ancestors.back()))v.clear();
          v.push_back({i,ancestors.back(),ancestors.size()-1});++origins;
        }else clear(g.t);
        break;
    case 80:{
        if(g.op==80){
          auto const&v=products[g.a];L floor=max(lastCoin,lastBit[g.bit]);
          size_t n=0;
          for(auto j=v.rbegin();j!=v.rend();++j){
            if(j->op<=floor||j->guard!=ancestors.back())break;
            ++n;
          }
          if(n){
            ++sites;accepted+=n;cout<<"hmr "<<i-1<<" bit "<<g.bit<<" target "<<g.a<<" origins";
            for(size_t k=v.size()-n;k<v.size();++k)cout<<' '<<v[k].op-1;
            cout<<'\n';
          }
        }
        lastBit[g.bit]=i;lastCoin=i;clear(g.a);break;
      }
    case 18:lastCoin=i;clear(g.a);break;
    case 17:case 16:clear(g.a);break;
    case 33:case 32:case 34:clear(g.a);clear(g.b);break;
    case 48:case 50:clear(g.a);clear(g.b);clear(g.t);break;
    case 64:case 65:case 66:lastBit[g.bit]=i;break;
    case 0:break;
    default:return 3;
   }
 }
 assert(ancestors.size()==1);
 cerr<<"audited origins "<<origins<<" eligible early HMR seams "<<sites<<" removable paid "<<accepted<<'\n';
}
