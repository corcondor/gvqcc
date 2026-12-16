// Exact bounded Boolean-function reuse on complete KMB tape. No new wires.
// Opaque fresh symbols are conservative overapproximations, never sampled equalities.
#include "native.hpp"
struct VecHash{size_t operator()(const vector<U>& a) const {size_t h=0x9e3779b9;for(auto v:a)h=(h^v)*0x85ebca6b;return h;}};
using F=vector<U>; const U CAP=12;
struct Algebra{
 vector<F> fs; unordered_map<F,U,VecHash> ids; unordered_map<L,U> products,terms; U atom=1;
 static L key(U x,U y){return (L(min(x,y))<<32)|max(x,y);}
 Algebra(){intern({});intern({0});}
 U intern(F f){auto it=ids.find(f);if(it!=ids.end())return it->second;U k=fs.size();fs.push_back(f);ids.emplace(move(f),k);return k;}
 U fresh(){return intern({atom++});}
 static F sx(const F&a,const F&b){F f;f.reserve(a.size()+b.size());set_symmetric_difference(a.begin(),a.end(),b.begin(),b.end(),back_inserter(f));return f;}
 U sum(U a,U b){if(a==b)return 0;if(!a)return b;if(!b)return a;F f=sx(fs[a],fs[b]);return f.size()>CAP?fresh():intern(move(f));}
 U term(U a,U b){if(a==0)return b;if(b==0||a==b)return a;L k=key(a,b);auto i=terms.find(k);if(i!=terms.end())return i->second;U v=atom++;terms.emplace(k,v);return v;}
 U mul(U a,U b){if(!a||!b)return 0;if(a==1)return b;if(b==1||a==b)return a;L k=key(a,b);auto it=products.find(k);if(it!=products.end())return it->second;U v;if(fs[a].size()*fs[b].size()<=CAP*2){F x;for(U i:fs[a])for(U j:fs[b])x.push_back(term(i,j));sort(x.begin(),x.end());F f;for(U z:x){if(!f.empty()&&f.back()==z)f.pop_back();else f.push_back(z);}v=f.size()<=CAP?intern(move(f)):fresh();}else v=fresh();products.emplace(k,v);return v;}
};
struct Edit{L at;vector<Gate> g;};
struct Scanner{
 Reader&r;Algebra alg;vector<U>q;vector<L>ver;struct Frame{unordered_map<U,U> saved;L bitkey;U cond;};vector<Frame>scope;unordered_map<L,U>bit_atoms;unordered_map<U,set<U>>live;deque<U> recent;vector<Edit> edits;L stat[3]={},saved[3]={},rules[4]={},epoch; U lookback;L since=0;
 Scanner(Reader&rr,L e,U l):r(rr),q(rr.Q),ver(rr.B),epoch(e),lookback(l){reset();if(r.Nreg==4165){vector<bool> data(r.Q);U nq=0;for(auto p:r.regs){U ns,n;memcpy(&ns,p.ptr,4);memcpy(&n,p.ptr+4,4);assert(p.len==8+ns+4*n);for(U j=0;j<n;j++){U id;memcpy(&id,p.ptr+8+ns+4*j,4);if(id>>31){id&=0x7fffffff;assert(id<r.Q&&!data[id]);data[id]=true;nq++;}}}assert(nq==840);for(U j=0;j<r.Q;j++)if(!data[j])setq(j,0);}}
 void reset(){alg=Algebra();live.clear();bit_atoms.clear();recent.clear();for(auto&f:scope){f.cond=alg.fresh();f.saved.clear();for(U j=0;j<r.Q;j++)f.saved[j]=alg.fresh();}for(U j=0;j<r.Q;j++){q[j]=alg.fresh();live[q[j]].insert(j);}since=0;}
 void setq(U i,U f){assert(i<r.Q);if(q[i]==f)return;if(!scope.empty())scope.back().saved.try_emplace(i,q[i]);auto it=live.find(q[i]);assert(it!=live.end()&&it->second.erase(i));if(it->second.empty())live.erase(it);q[i]=f;live[f].insert(i);if(lookback){auto p=find(recent.begin(),recent.end(),i);if(p!=recent.end())recent.erase(p);recent.push_front(i);if(recent.size()>lookback)recent.pop_back();}}
 U cb(U b){assert(b<r.B);L k=ver[b]*L(r.B)+b;for(auto&f:scope)if(f.bitkey==k)return 1;auto it=bit_atoms.find(k);if(it!=bit_atoms.end())return it->second;U v=alg.fresh();bit_atoms[k]=v;return v;}
 Gate newgate(int op,U a,U b,Gate old){Gate g{};g.op=op|(old.op&128);g.a=a;g.b=b;g.cond=old.cond;return g;}
 optional<U> witness(U f,U excluded,U also=UINT32_MAX){auto it=live.find(f);if(it==live.end())return {};for(U x:it->second)if(x!=excluded&&x!=also)return x;return {};}
 optional<vector<U>> represent(U f,U exclude){if(f==0)return vector<U>{};if(auto x=witness(f,exclude))return vector<U>{*x};if(!lookback)return {};for(U x:recent){if(x==exclude||q[x]==0)continue;F k=Algebra::sx(alg.fs[f],alg.fs[q[x]]);if(k.size()>CAP)continue;auto it=alg.ids.find(k);if(it==alg.ids.end())continue;if(auto y=witness(it->second,exclude,x))return vector<U>{x,*y};}return {};}
 void replace(L i,Gate g,U prod,U target,bool phase){vector<Gate>o;int kind=0;if(prod==0){kind=0;}else if(prod==1){o.push_back(newgate(phase?0x10:0x11,target,0,g));kind=1;}else{auto v=represent(prod,phase?UINT32_MAX:target);if(!v)return;for(U x:*v){if(phase&&x==target)o.push_back(newgate(0x10,target,0,g));else o.push_back(newgate(phase?0x20:0x21,x,target,g));}kind=v->size()==1?2:3;}edits.push_back({i,move(o)});saved[phase?0:1]++;rules[kind]++;}
 void step(L i,Gate g){if(since++>=epoch||alg.fs.size()>2000000)reset();int op=g.op&127;U a=g.a,b=g.b,t=g.t;
  if(g.op==129){U k=cb(g.cond);scope.push_back({{},ver[g.cond]*L(r.B)+g.cond,k});return;}if(op==1){assert(g.op==1&&!scope.empty());auto f=move(scope.back());scope.pop_back();for(auto [j,old]:f.saved){if(!scope.empty())scope.back().saved.try_emplace(j,old);if(q[j]!=old)setq(j,alg.sum(old,alg.mul(f.cond,alg.sum(old,q[j]))));}return;}
  if(op==6){reset();return;}U k=(g.op&128)?cb(g.cond):1;
  auto plus=[&](U x,U y){setq(x,alg.sum(q[x],y));};auto guarded=[&](U v){return alg.mul(k,v);};
  int n=(op>>4)&3;if(n>=1)assert(a<r.Q);if(n>=2)assert(b<r.Q);if(n==3)assert(t<r.Q);
  switch(op){case 0:case 0x10:case 0x20:case 7:case 0x17:case 0x47:break;
   case 0x11:plus(a,k);break;case 0x12:case 0x50:plus(a,guarded(q[a]));if(op==0x50){assert(g.bit<r.B);ver[g.bit]=i+1;}break;
   case 0x21:plus(b,guarded(q[a]));break;
   case 0x22:{U d=guarded(alg.sum(q[a],q[b]));plus(a,d);plus(b,d);break;}
   case 0x30:{stat[0]++;U before=edits.size();replace(i,g,alg.mul(q[a],q[b]),t,true);if(edits.size()==before)replace(i,g,alg.mul(q[a],q[t]),b,true);if(edits.size()==before)replace(i,g,alg.mul(q[b],q[t]),a,true);break;}
   case 0x31:{stat[1]++;U f=alg.mul(q[a],q[b]);replace(i,g,f,t,false);plus(t,guarded(f));break;}
   case 0x32:{stat[2]++;U d=guarded(alg.mul(q[a],alg.sum(q[b],q[t])));plus(b,d);plus(t,d);break;}
   case 0x40:case 0x41:case 0x42:assert(g.bit<r.B);ver[g.bit]=i+1;break;
   default:throw runtime_error("unsupported opcode "+to_string(op)+" at "+to_string(i));
  }
 }
};
int main(int argc,char**argv){if(argc<2||argc>5)return 2;Reader r(argv[1]);Scanner s(r,argc>=4?stoull(argv[3]):32768,argc>=5?stoul(argv[4]):16);assert(s.epoch>0&&s.lookback<=900);for(L i=0;i<r.counts[0];i++)s.step(i,r.read(i));assert(s.scope.empty());for(int j=2;j<=9;j++)assert(r.idx[j]*4==r.P[j].len);L old=s.stat[0]+s.stat[1]+s.stat[2],savings=s.saved[0]+s.saved[1];assert(savings==s.edits.size());L no=r.counts[0];for(auto&e:s.edits)no+=L(e.g.size())-1; if(argc>=3&&string(argv[2])!="-"){assert(!ifstream(argv[2]).good());r.reset();Writer out(r,r.B);size_t j=0;for(L i=0;i<r.counts[0];i++){auto g=r.read(i);if(j<s.edits.size()&&s.edits[j].at==i){for(auto x:s.edits[j++].g)out.put(x);}else out.put(g);}assert(j==s.edits.size()&&out.a[2].size()==old-savings&&out.ops.size()==no);out.write(argv[2]);}
 cout<<"{\"width\":"<<r.Q<<",\"old_ops\":"<<r.counts[0]<<",\"new_ops\":"<<no<<",\"old_static_paid\":"<<old<<",\"new_static_paid\":"<<old-savings<<",\"saved_static_paid\":"<<savings<<",\"saved_CCX\":"<<s.saved[1]<<",\"saved_CCZ\":"<<s.saved[0]<<",\"zero\":"<<s.rules[0]<<",\"one\":"<<s.rules[1]<<",\"single_live\":"<<s.rules[2]<<",\"two_live\":"<<s.rules[3]<<",\"epoch\":"<<s.epoch<<",\"lookback\":"<<s.lookback<<"}\n";
}
