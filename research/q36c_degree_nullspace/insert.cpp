// Exact phase of a product of up to six signed affine equations.
// Dirty borrowed qubits are restored by a recursive phase commutator.
#include "../claude_dqi_debt_relocation_20261202/kmbm.h"
#include <algorithm>
#include <array>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <bitset>
#include <utility>
struct Lit{std::vector<u32> qs;bool neg=false;};
struct F{u64 at;std::vector<Lit> ls;};
struct I{size_t pos;std::vector<u8> v;};
int main(int argc,char**argv){
  if(argc!=5)return 2;
  Kmb K;K.load(argv[1]);if(K.nq!=900)return 3;
  std::ifstream in(argv[2]);std::vector<F> fs;std::string line;
  while(std::getline(in,line)){
    std::istringstream ss(line);F f;size_t n;
    if(!(ss>>f.at>>n)||n>6)return 3;
    for(size_t i=0;i<n;i++){
      size_t m;int neg;if(!(ss>>neg>>m)||(neg!=0&&neg!=1)||m==0||m>900)return 3;
      Lit l;l.neg=bool(neg);
      for(size_t j=0;j<m;j++){u32 q;if(!(ss>>q)||q>=900||(!l.qs.empty()&&q<=l.qs.back()))return 3;l.qs.push_back(q);}
      f.ls.push_back(std::move(l));
    }
    std::string extra;if(ss>>extra)return 3;fs.push_back(std::move(f));
  }
  if(!in.eof()||fs.empty())return 3;
  u32 m=std::stoul(argv[3]);if(m>=K.nb)return 3;
  std::sort(fs.begin(),fs.end(),[](auto&a,auto&b){return a.at<b.at;});
  std::array<std::vector<I>,10> edits;std::array<u64,10> extra{};
  KDec d(K);KOp o;size_t k=0;int depth=0;u64 ccx=0,ccz=0;
  while(d.i<K.nops){
    if(k<fs.size()&&fs[k].at==d.i){
      if(depth!=0)throw std::runtime_error("cut in conditional scope");
      std::array<std::vector<u8>,10> a;
      auto byte=[&](int s,u8 x){a[s].push_back(x);};
      auto word=[&](int s,u32 x){for(int j=0;j<4;j++)byte(s,u8(x>>(8*j)));};
      auto emit=[&](u8 op,u32 q=0,u32 r=0,u32 t=0){
        if(op==OP_CCX)ccx++;if(op==OP_CCZ)ccz++;
        byte(1,op|128);int cat=(op>>4)&3;
        if(cat==3){if(q==r||q==t||r==t)throw std::runtime_error("bad triple");word(2,q);word(3,r);word(4,t);}
        else if(cat==2){if(q==r)throw std::runtime_error("bad pair");word(5,q);word(6,r);}
        else if(cat==1)word(7,q);
        word(9,m);
      };
      auto phase=[&](auto&& self,const std::vector<u32>& v,std::bitset<900> banned)->void{
        if(v.empty()){emit(OP_NEG);return;}
        if(v.size()==1){emit(OP_Z,v[0]);return;}
        if(v.size()==2){emit(OP_CZ,v[0],v[1]);return;}
        if(v.size()==3){emit(OP_CCZ,v[0],v[1],v[2]);return;}
        u32 z=0;while(z<900&&banned[z])z++;
        if(z==900)throw std::runtime_error("no dirty scratch");
        banned.set(z);
        std::vector<u32> rest{z};rest.insert(rest.end(),v.begin()+2,v.end());
        emit(OP_CCX,v[0],v[1],z);
        self(self,rest,banned);
        emit(OP_CCX,v[0],v[1],z);
        self(self,rest,banned);
      };
      while(k<fs.size()&&fs[k].at==d.i){
        auto x=fs[k++];
        // A signed affine literal is an equation L(q)=rhs. Reduce this
        // system before synthesizing the conjunction of all equations.
        struct Row{std::bitset<900> bits;bool rhs=false;};
        std::map<u32,Row> rows;
        for(auto l:x.ls){
          Row r;for(u32 q:l.qs)r.bits.flip(q);r.rhs=!l.neg;
          for(auto& [p,s]:rows)if(r.bits[p]){r.bits^=s.bits;r.rhs^=s.rhs;}
          if(r.bits.none()){if(r.rhs)throw std::runtime_error("contradictory cube");continue;}
          u32 p=0;while(!r.bits[p])p++;
          for(auto& [q,s]:rows)if(s.bits[p]){s.bits^=r.bits;s.rhs^=r.rhs;}
          rows.emplace(p,std::move(r));
        }
        std::vector<u32> piv,flips;std::vector<std::pair<u32,u32>> cx;
        std::bitset<900> banned;
        for(auto& [p,r]:rows){piv.push_back(p);banned.set(p);}
        for(auto& [p,r]:rows){
          for(u32 q=0;q<900;q++)if(q!=p&&r.bits[q]){
            if(banned[q])throw std::runtime_error("not RREF");
            cx.push_back({q,p});emit(OP_CX,q,p);
          }
          if(!r.rhs)flips.push_back(p);
        }
        for(u32 p:flips)emit(OP_X,p);
        phase(phase,piv,banned);
        for(auto it=flips.rbegin();it!=flips.rend();++it)emit(OP_X,*it);
        for(auto it=cx.rbegin();it!=cx.rend();++it)emit(OP_CX,it->first,it->second);
      }
      for(int s=1;s<=9;s++)if(!a[s].empty()){extra[s]+=a[s].size();edits[s].push_back({d.c[s],std::move(a[s])});}
    }
    d.next(o);
    if(o.base==OP_POP)depth+=(o.op&128)?1:-1;
    if(depth<0)return 4;
  }
  if(k!=fs.size()||depth||ccx+ccz>128)return 4;
  u8 hdr[104];memcpy(hdr,K.d.data(),104);u64 h[9];memcpy(h,hdr+32,72);
  h[0]+=extra[1];h[1]+=extra[2]/4;h[2]+=extra[5]/4;h[3]+=extra[7]/4;h[4]+=extra[8]/4;h[5]+=extra[9]/4;memcpy(hdr+32,h,72);
  FILE*out=fopen(argv[4],"wb");if(!out)return 3;
  auto wr=[&](const void*p,size_t n){if(n&&fwrite(p,1,n,out)!=n)throw std::runtime_error("write failed");};
  wr(hdr,104);size_t p=104;
  while(p+16<=K.d.size()){
    u64 h2[2];memcpy(h2,&K.d[p],16);p+=16;size_t end=p+h2[1];u64 id=h2[0];if(end>K.d.size())return 4;
    if(id>=1&&id<=9){h2[1]+=extra[id];wr(h2,16);size_t a=p;for(auto&x:edits[id]){if(x.pos<a||x.pos>end)return 4;wr(K.d.data()+a,x.pos-a);wr(x.v.data(),x.v.size());a=x.pos;}wr(K.d.data()+a,end-a);}
    else{wr(h2,16);wr(K.d.data()+p,end-p);}
    p=end;
  }
  if(p!=K.d.size()||fclose(out))return 4;
  printf("PHASE_COVER terms %zu inserted_ops %llu added_CCX %llu added_CCZ %llu static_paid %llu width 900 HMR_unchanged\n",fs.size(),(unsigned long long)extra[1],(unsigned long long)ccx,(unsigned long long)ccz,(unsigned long long)(ccx+ccz));
}
