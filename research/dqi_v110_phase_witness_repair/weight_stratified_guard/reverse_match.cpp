#include "native.hpp"
constexpr U W=32;
constexpr L P=0x9e3779b185ebca87ULL;
L code(Gate g){
 U a=g.a,b=g.b;
 if((g.op&127)==49 && a>b)swap(a,b);
 return (L(g.op&127)<<36)|(L(a)<<24)|(L(b)<<12)|L(g.t);
}
bool isgate(Gate g){return g.op==33||g.op==49;}
int main(int argc,char**argv){
 if(argc!=2) return 2;
 Reader r(argv[1]); vector<L> kernel, tail, at; 
 for(L i=0;i<r.counts[0];i++){
  auto g=r.read(i);
  if(i>=777600000&&i<777725000){assert(isgate(g));kernel.push_back(code(g));}
  if(i>=862000000&&i<867676481&&isgate(g)){tail.push_back(code(g));at.push_back(i);}
 }
 reverse(kernel.begin(),kernel.end());
 L pw=1;for(U i=1;i<W;i++)pw*=P;
 unordered_map<L,vector<U>> table;
 auto each=[&](vector<L> const&v,auto cb){
  L h=0;for(U i=0;i<W;i++)h=h*P+v[i];
  cb(h,0u);
  for(U i=W;i<v.size();i++){h=(h-v[i-W]*pw)*P+v[i];cb(h,i-W+1);}
 };
 each(kernel,[&](L h,U k){table[h].push_back(k);});
 U longest=0,k0=0,t0=0;
 each(tail,[&](L h,U t){
   auto it=table.find(h);
   if(it==table.end())return;
   for(auto k:it->second){
     if(k&&t&&kernel[k-1]==tail[t-1])continue;
     if(!equal(kernel.begin()+k,kernel.begin()+k+W,tail.begin()+t))continue;
     U m=W;
     while(t+m<tail.size()&&k+m<kernel.size()&&kernel[k+m]==tail[t+m])m++;
     if(m>longest){longest=m;k0=k;t0=t;}
   }
 });
 cout<<"{\"scope\":\"exact reversed gate signature search; tail filters to unconditioned CX/CCX\",\"length\":"<<longest;
 if(longest)cout<<",\"forward_begin\":"<<777725000-k0-longest<<",\"forward_end\":"<<777725000-k0
                <<",\"return_first\":"<<at[t0]<<",\"return_last\":"<<at[t0+longest-1]
                <<",\"return_physically_contiguous\":"<<(at[t0+longest-1]-at[t0]+1==longest?"true":"false");
 cout<<"}\n";
}
