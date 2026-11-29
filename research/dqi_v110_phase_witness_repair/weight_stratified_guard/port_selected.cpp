#include "native.hpp"
// Match complete CCX signatures, then verify all 1-qubit/2-qubit/3-qubit
// value operators between matched CCXs, skipping classical bookkeeping.
constexpr L p=0x9e3779b185ebca87ULL;
using Window=vector<pair<L,L>>;
L code(Gate g) {
 U a=g.a,b=g.b,k=g.op&127;
 if(k==49&&a>b)swap(a,b);
 return (L(k)<<36)|(L(a)<<24)|(L(b)<<12)|L(g.t);
}
bool value(Gate g) {
 U k=g.op&127;return k==17||k==18||k==33||k==34||k==49||k==50||k==80;
}
Window grab(Reader &r,L lo,L hi) {
 Window w;r.reset();
 for(L i=0;i<hi;i++){auto g=r.read(i);if(i>=lo&&value(g))w.push_back({i,code(g)});}
 return w;
}
vector<pair<L,U>> ccx(Window const &w){
 vector<pair<L,U>> out;
 for(U i=0;i<w.size();i++)if(w[i].second>>36==49)out.push_back({w[i].second,i});
 return out;
}
int main(int argc,char**argv){
 if(argc!=3)return 2;
 Reader a(argv[1]),b(argv[2]);
 auto W=vector<Window>{grab(a,777600000,777725000),grab(a,778225000,778350000)};
 set<L> selected; {ifstream f("gate_selected.txt");for(L i;f>>i;)selected.insert(i);}
 vector<vector<pair<L,U>>> c={ccx(W[0]),ccx(W[1])};
 vector<L> needle(2,0),power(2,1);
 for(U j=0;j<2;j++)for(U k=0;k<c[j].size();k++){needle[j]=needle[j]*p+c[j][k].first;if(k)power[j]*=p;}
 vector<deque<pair<L,L>>> hist(2); // value code, original instruction
 vector<L> digest(2,0);
 vector<vector<pair<L,L>>> hits(2);
 for(L i=0;i<b.counts[0];i++){
   auto g=b.read(i);if((g.op&127)!=49)continue;
   L x=code(g);
   for(U j=0;j<2;j++){
      auto &d=hist[j];auto &h=digest[j];const U n=c[j].size();
      if(d.size()==n){h-=d.front().first*power[j];d.pop_front();}
      h=h*p+x;d.push_back({x,i});
      if(d.size()!=n||h!=needle[j])continue;
      bool eq=true;for(U k=0;k<n;k++)eq&=d[k].first==c[j][k].first;
      if(eq)hits[j].push_back({d.front().second,d.back().second});
   }
 }
 cout<<"[\n";
 for(U j=0;j<2;j++){
   cout<<"{\"w\":"<<j<<",\"num_ccx\":"<<c[j].size()<<",\"hits\":[";
   for(U k=0;k<hits[j].size();k++){
      auto [lo,hi]=hits[j][k];
      auto v=grab(b,lo,hi+1);
      U first=c[j].front().second,last=c[j].back().second;
      bool same=(v.size()==last+1-first);
      if(same)for(U q=0;q<v.size();q++)same&=v[q].second==W[j][first+q].second;
      if(k)cout<<",";
      cout<<"{\"first\":"<<lo<<",\"last\":"<<hi<<",\"value_stream_match\":"<<(same?"true":"false")<<",\"selected\":[";
      bool prev=false;
      if(same)for(U q=0;q<v.size();q++){
        auto from=W[j][first+q].first;
        if(selected.count(from)){if(prev)cout<<",";prev=true;cout<<"["<<from<<","<<v[q].first<<"]";}
      }
      cout<<"]}";
   }
   cout<<"]}"<<(j==0?",":"")<<"\n";
 }
 cout<<"]\n";
}
