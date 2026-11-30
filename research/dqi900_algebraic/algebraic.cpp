#include "../dqi900_score/vendor/native.hpp"
// Exact quadratic-map resynthesis. No clean-input assumptions, HMR changes,
// classical operations, or enclosing scope boundaries are introduced.
struct B {
 array<L,15>x{};
 B&operator^=(const B&b){for(int i=0;i<15;i++)x[i]^=b.x[i];return *this;}
 B operator^(const B&b)const{B c=*this;return c^=b;}
 bool operator==(const B&b)const{return x==b.x;}bool operator<(const B&b)const{return x<b.x;}
 bool zero()const{for(L v:x)if(v)return false;return true;}
 bool has(int i)const{return x[i/64]>>(i%64)&1;}
 void set(int i){x[i/64]|=1ull<<(i%64);}
 vector<int>bits()const{vector<int>v;for(int k=0;k<15;k++)for(L a=x[k];a;a&=a-1)v.push_back(64*k+__builtin_ctzll(a));return v;}
};
bool overlap(const B&a,const B&b){for(int i=0;i<15;i++)if(a.x[i]&b.x[i])return true;return false;}
void uni(B&a,const B&b){for(int i=0;i<15;i++)a.x[i]|=b.x[i];}
struct Term{B a,b,w;};
Gate cx(int a,int b){Gate g;g.op=33;g.a=a;g.b=b;return g;}
Gate sw(int a,int b){Gate g;g.op=34;g.a=a;g.b=b;return g;}
Gate ccx(int a,int b,int t){Gate g;g.op=49;g.a=a;g.b=b;g.t=t;return g;}
bool allowed(Gate g){return g.op==33||g.op==34||g.op==49;}
int mul(int a,int b){int z=0;for(;b;b>>=1){if(b&1)z^=a;a<<=1;if(a&4096)a^=4179;}return z;}
int lin(const vector<int>&cols,int v){int z=0;for(int j=0;v;v>>=1,j++)if(v&1)z^=cols[j];return z;}
vector<int> inverse(const vector<int>&cols){vector<int>v(4096,-1);for(int x=0;x<4096;x++){int y=lin(cols,x);if(v[y]>=0)return {};v[y]=x;}return v;}
struct ETerm{int a,b,w;};
vector<vector<ETerm>> seeds;
void loadseeds(string path){ifstream f(path);assert(f);int n;f>>n;for(int k=0;k<n;k++){int count;f>>count;vector<ETerm>v(count);for(auto&t:v)f>>t.a>>t.b>>t.w;assert(count==42);for(int i=0;i<12;i++)for(int j=0;j<12;j++){int w=0;for(auto&t:v)if((t.a>>i&1)&&(t.b>>j&1))w^=t.w;assert(w==mul(1<<i,1<<j));}seeds.push_back(v);}}
// A canonical sparse Boolean polynomial, with a vector-valued output.
// Equal monomials are combined by exact XOR, never by a hash equality.
using Poly=map<pair<int,int>,B>;
Poly polynomial(const vector<Term>&ts){Poly p;for(auto&t:ts)for(int a:t.a.bits())for(int b:t.b.bits())p[minmax(a,b)]^=t.w;for(auto i=p.begin();i!=p.end();)if(i->second.zero())i=p.erase(i);else ++i;return p;}
Poly fullmap(const vector<B>&M,const vector<Term>&ts){
 vector<B>cols(900);for(int i=0;i<900;i++)for(int j:M[i].bits())cols[j].set(i);
 auto p=polynomial(ts);for(auto&[mon,v]:p){B w;for(int i:v.bits())w^=cols[i];v=w;}
 for(int i=0;i<900;i++)p[{i,i}]^=cols[i];for(auto i=p.begin();i!=p.end();)if(i->second.zero())i=p.erase(i);else ++i;return p;
}
void simplify(vector<Term>&ts){
 for(int pass=0;pass<4;pass++){
  // Independent linear forms a,b span exactly three nonzero forms.
  // Their three pairwise products have the same polar quadratic part;
  // changing the chosen pair costs only a free linear contribution.
  vector<Term>normalized;
  for(auto t:ts){if(t.a.zero()||t.b.zero()||t.w.zero())continue;
   if(t.a==t.b){normalized.push_back(t);continue;}
   array<B,3>plane={t.a,t.b,t.a^t.b};sort(plane.begin(),plane.end());B d;
   for(int i=0;i<15;i++)d.x[i]=(t.a.x[i]&t.b.x[i])^(plane[0].x[i]&plane[1].x[i]);
   normalized.push_back({plane[0],plane[1],t.w});if(!d.zero())normalized.push_back({d,d,t.w});
  }
  ts=move(normalized);
  map<pair<B,B>,B>m;for(auto t:ts){if(t.b<t.a)swap(t.a,t.b);if(!t.a.zero()&&!t.b.zero())m[{t.a,t.b}]^=t.w;}
  ts.clear();for(auto&[ab,w]:m)if(!w.zero())ts.push_back({ab.first,ab.second,w});
  for(int i=0;i<(int)ts.size();i++)if(!ts[i].w.zero())for(int j=i+1;j<(int)ts.size();j++)if(!ts[j].w.zero()&&ts[i].w==ts[j].w){
   if(ts[i].a==ts[j].a){ts[i].b^=ts[j].b;ts[j].w={};}
   else if(ts[i].a==ts[j].b){ts[i].b^=ts[j].a;ts[j].w={};}
   else if(ts[i].b==ts[j].a){ts[i].a^=ts[j].b;ts[j].w={};}
   else if(ts[i].b==ts[j].b){ts[i].a^=ts[j].a;ts[j].w={};}
  }
  // Jointly contract three products with dependent output directions:
  // ab*w + ac*v + bc*(w+v) = b*(a+c)*w + c*(a+b)*v.
  // This is a vector-valued identity, not separate scalar optimizations.
  if(ts.size()<=256){map<pair<B,B>,vector<int>>index;
   for(int k=0;k<(int)ts.size();k++)if(!ts[k].w.zero()){B a=ts[k].a,b=ts[k].b;if(b<a)swap(a,b);index[{a,b}].push_back(k);}
   for(int i=0;i<(int)ts.size();i++)if(!ts[i].w.zero())for(int j=i+1;j<(int)ts.size();j++)if(!ts[j].w.zero()){
    B a,b,c;bool shared=true;
    if(ts[i].a==ts[j].a){a=ts[i].a;b=ts[i].b;c=ts[j].b;}
    else if(ts[i].a==ts[j].b){a=ts[i].a;b=ts[i].b;c=ts[j].a;}
    else if(ts[i].b==ts[j].a){a=ts[i].b;b=ts[i].a;c=ts[j].b;}
    else if(ts[i].b==ts[j].b){a=ts[i].b;b=ts[i].a;c=ts[j].a;}
    else shared=false;if(!shared)continue;
    B x=b,y=c;if(y<x)swap(x,y);auto found=index.find({x,y});if(found==index.end())continue;
    for(int k:found->second)if(k!=i&&k!=j&&!ts[k].w.zero()&&ts[k].w==(ts[i].w^ts[j].w)&&((ts[k].a==x&&ts[k].b==y)||(ts[k].a==y&&ts[k].b==x))){
     ts[i].a=b;ts[i].b=a^c;ts[j].a=c;ts[j].b=a^b;ts[k].w={};break;
    }
   }
  }
 }
 ts.erase(remove_if(ts.begin(),ts.end(),[](auto&t){return t.a.zero()||t.b.zero()||t.w.zero();}),ts.end());
}
vector<Gate> emit_terms(const vector<Term>&ts){vector<Gate>g;
 for(auto&t:ts){auto a=t.a.bits(),b=t.b.bits(),w=t.w.bits();assert(!a.empty()&&!b.empty()&&!w.empty());
  if(t.a==t.b){for(int i:a)for(int j:w)g.push_back(cx(i,j));continue;}
  // Choose a physical pivot belonging to a but not b; b is then preserved
  // while a is computed. Distinct linear forms always admit such an order.
  B aa=t.a,bb=t.b;if(!any_of(a.begin(),a.end(),[&](int i){return !bb.has(i);}))swap(aa,bb);
  a=aa.bits();b=bb.bits();int p=-1;for(int i:a)if(!bb.has(i)){p=i;break;}assert(p>=0);int q=b[0],z=w[0];assert(p!=q&&!aa.has(z)&&!bb.has(z));
  vector<Gate>pre;for(int i:b)if(i!=q)pre.push_back(cx(i,q));
  // Computing b may change q in the a form. Substitute q_old=q_new+sum b_other.
  B adjust=aa;if(aa.has(q))for(int i:b)if(i!=q)adjust.x[i/64]^=1ull<<(i%64);
  for(int i:adjust.bits())if(i!=p)pre.push_back(cx(i,p));
  g.insert(g.end(),pre.begin(),pre.end());for(int j:w)if(j!=z)g.push_back(cx(z,j));g.push_back(ccx(p,q,z));for(int j:w)if(j!=z)g.push_back(cx(z,j));
  g.insert(g.end(),pre.rbegin(),pre.rend());
 }
 return g;
}
// Share the input parity bases and the dirty output basis across all products.
// Restore their final linear map once, rather than undoing every parity.
vector<Gate> emit_persistent(const vector<Term>&ts){
 B allin,allout;for(auto&t:ts){uni(allin,t.a);uni(allin,t.b);uni(allout,t.w);}auto input=allin.bits(),output=allout.bits();assert(!overlap(allin,allout));if(input.size()+output.size()>96)return emit_terms(ts);
 vector<Gate>g;vector<B>M(900),I(900);for(int i=0;i<900;i++)M[i].set(i),I[i].set(i);
 auto parity=[](const B&a,const B&b){int v=0;for(int j=0;j<15;j++)v^=__builtin_parityll(a.x[j]&b.x[j]);return v;};
 auto change=[&](int a,int b){g.push_back(cx(a,b));M[b]^=M[a];I[a]^=I[b];};
 auto coord=[&](const B&f){B c;for(int i:input)if(parity(f,I[i]))c.set(i);return c;};
 auto prepare=[&](const B&f,int forbid,const B&next){B c=coord(f),future=coord(next);auto ids=c.bits();int p=-1,score=100000;
  for(int i:ids)if(i!=forbid){B v=future;if(v.has(i)){v^=c;v.x[i/64]^=1ull<<(i%64);}int s=v.bits().size();if(s<score){score=s;p=i;}}
  assert(p>=0);for(int i:ids)if(i!=p)change(i,p);return p;
 };
 vector<Term>linear;
 for(size_t index=0;index<ts.size();index++){auto&t=ts[index];if(t.a==t.b){linear.push_back(t);continue;}
  B next=index+1<ts.size()?ts[index+1].a:B{};int p=prepare(t.a,-1,t.b),q=prepare(t.b,p,next);
  B v,future;for(int i:output){if(parity(M[i],t.w))v.set(i);if(index+1<ts.size()&&parity(M[i],ts[index+1].w))future.set(i);}
  auto ids=v.bits();assert(!ids.empty());int z=-1,score=100000;for(int i:ids){B a=future;if(a.has(i)){a^=v;a.x[i/64]^=1ull<<(i%64);}int s=a.bits().size();if(s<score){score=s;z=i;}}
  for(int i:ids)if(i!=z)change(z,i);g.push_back(ccx(p,q,z));
 }
 // Apply the inverse net frame in elimination order. The logical products
 // remain on arbitrary dirty outputs; this is not a clean-ancilla trick.
 vector<int>active=input;active.insert(active.end(),output.begin(),output.end());sort(active.begin(),active.end());
 for(int j:active){int p=-1;for(int i:active)if(i>=j&&M[i].has(j)){p=i;break;}assert(p>=0);if(p!=j){g.push_back(sw(p,j));swap(M[p],M[j]);swap(I[p],I[j]);}for(int i:active)if(i!=j&&M[i].has(j))change(j,i);}
 for(int i=0;i<900;i++){B b;b.set(i);assert(M[i]==b);}
 auto extra=emit_terms(linear);g.insert(g.end(),extra.begin(),extra.end());return g;
}
// Recover the field-coordinate isomorphism from the actual physical tensor.
// This accepts permuted / independently transformed bases, then certifies
// every one of the 144 bilinear basis products before using an elliptic seed.
vector<vector<Term>> elliptic(const vector<Term>&ts){
 vector<vector<Term>>results;if(ts.size()!=42)return results;B ins,outs;array<int,900>par; iota(par.begin(),par.end(),0);
 function<int(int)>find=[&](int a){return par[a]==a?a:par[a]=find(par[a]);};auto join=[&](int a,int b){par[find(a)]=find(b);};
 for(auto&t:ts){uni(ins,t.a);uni(ins,t.b);uni(outs,t.w);for(auto f:{t.a,t.b}){auto v=f.bits();for(int i:v)join(v[0],i);}}
 auto inputs=ins.bits(),outputs=outs.bits();if(inputs.size()!=24||outputs.size()!=12)return results;
 map<int,vector<int>>groups;for(int i:inputs)groups[find(i)].push_back(i);if(groups.size()!=2)return results;auto it=groups.begin();auto left=(it++)->second,right=it->second;if(left.size()!=12||right.size()!=12)return results;
 int table[12][12]={};for(auto&t:ts){B a=t.a,b=t.b;if(!a.has(left[0])&&find(a.bits()[0])!=find(left[0]))swap(a,b);if(find(a.bits()[0])!=find(left[0])||find(b.bits()[0])!=find(right[0]))return {};
  int w=0;for(int z=0;z<12;z++)if(t.w.has(outputs[z]))w|=1<<z;for(int i=0;i<12;i++)if(a.has(left[i]))for(int j=0;j<12;j++)if(b.has(right[j]))table[i][j]^=w;
 }
 vector<int>R(12),Lcols(12);for(int i=0;i<12;i++){R[i]=table[i][0];Lcols[i]=table[0][i];}auto Ri=inverse(R),Li=inverse(Lcols);if(Ri.empty()||Li.empty())return {};
 auto raw=[&](int a,int b){int z=0;for(int i=0;i<12;i++)if(a>>i&1)for(int j=0;j<12;j++)if(b>>j&1)z^=table[i][j];return z;};
 auto star=[&](int a,int b){return raw(Ri[a],Li[b]);};int one=table[0][0];vector<int>iso,ii;
 for(int root=1;root<4096;root++){vector<int>powers;int v=one,sum=0;for(int i=0;i<=12;i++){if(i<12)powers.push_back(v);if(4179>>i&1)sum^=v;v=star(v,root);}if(sum)continue;auto inv=inverse(powers);if(!inv.empty()){iso=move(powers);ii=move(inv);break;}}
 if(iso.empty())return {};vector<int>uc(12),vc(12);for(int i=0;i<12;i++){uc[i]=ii[R[i]];vc[i]=ii[Lcols[i]];}
 for(int i=0;i<12;i++)for(int j=0;j<12;j++)if(lin(iso,mul(uc[i],vc[j]))!=table[i][j])return {};
 for(auto&seed:seeds){vector<Term>nt;for(auto e:seed){Term t;for(int i=0;i<12;i++){if(__builtin_parity(unsigned(e.a&uc[i])))t.a.set(left[i]);if(__builtin_parity(unsigned(e.b&vc[i])))t.b.set(right[i]);}int v=lin(iso,e.w);for(int i=0;i<12;i++)if(v>>i&1)t.w.set(outputs[i]);nt.push_back(t);}assert(polynomial(nt)==polynomial(ts));results.push_back(move(nt));}
 return results;
}
struct Patch{L lo,hi;vector<Gate>g;L oldpaid,newpaid;bool ellipse;};
vector<Patch>patches;L segments=0,compatible=0,field_matches=0,elliptic_selected=0,proofs=0,inspected_paid=0;map<int,L>hist;
void inspect(L lo,const vector<Gate>&g){
 int paid=count_if(g.begin(),g.end(),[](auto x){return x.op==49;});if(!paid)return;segments++;hist[paid]++;inspected_paid+=paid;
 vector<B>M(900),I(900);for(int i=0;i<900;i++)M[i].set(i),I[i].set(i);vector<Term>ts;B in,out;vector<Gate>linear;set<int>active;
 for(size_t k=0;k<g.size();k++){auto x=g[k];active.insert(x.a);active.insert(x.b);if(x.op==33){M[x.b]^=M[x.a];I[x.a]^=I[x.b];linear.push_back(x);}else if(x.op==34){swap(M[x.a],M[x.b]);swap(I[x.a],I[x.b]);linear.push_back(x);}else{
   Term t{M[x.a],M[x.b],I[x.t]};B ni=in,no=out;uni(ni,t.a);uni(ni,t.b);uni(no,t.w);
   if(overlap(ni,no)){if(k>0&&k<g.size()){inspect(lo,vector<Gate>(g.begin(),g.begin()+k));inspect(lo+k,vector<Gate>(g.begin()+k,g.end()));}return;}
   in=ni;out=no;ts.push_back(t);active.insert(x.t);
  }}
 compatible++;auto reduced=ts;simplify(reduced);
 auto choices=elliptic(reduced);if(!choices.empty())field_matches++;
 vector<Gate>best=emit_terms(reduced);bool ellipse=false;L bestpaid=count_if(best.begin(),best.end(),[](auto x){return x.op==49;});
 auto persistent=emit_persistent(reduced);if(persistent.size()<best.size())best=move(persistent);
 for(auto&choice:choices){auto v=emit_terms(choice);auto v2=emit_persistent(choice);if(v2.size()<v.size())v=move(v2);L np=42;if(np<bestpaid||(np==bestpaid&&v.size()<best.size())){best=move(v);bestpaid=np;ellipse=true;}}
 // Synthesize the net linear map jointly, removing intermediate frame moves.
 auto rows=M;vector<Gate>elim;vector<int>ids(active.begin(),active.end());bool short_enough=true;
 for(int j:ids){int p=-1;for(int i:ids)if(i>=j&&rows[i].has(j)){p=i;break;}assert(p>=0);if(p!=j){swap(rows[p],rows[j]);elim.push_back(sw(p,j));}for(int i:ids)if(i!=j&&rows[i].has(j)){rows[i]^=rows[j];elim.push_back(cx(j,i));}if(elim.size()>linear.size()){short_enough=false;break;}}
 if(short_enough){reverse(elim.begin(),elim.end());linear=move(elim);}best.insert(best.end(),linear.begin(),linear.end());
 if(bestpaid>L(paid)||(bestpaid==L(paid)&&best.size()>=g.size())||(bestpaid<L(paid)&&best.size()>g.size()+64))return;
 auto original=polynomial(ts);assert(polynomial(reduced)==original);
 // Independently interpret the emitted gates as exact degree<=2 polynomials.
 // Compare the complete linear and quadratic maps, including dirty outputs.
 vector<B>NM(900),NI(900);for(int i=0;i<900;i++)NM[i].set(i),NI[i].set(i);vector<Term>nts;B nin,nout;
 for(auto x:best)if(x.op==33){NM[x.b]^=NM[x.a];NI[x.a]^=NI[x.b];}else if(x.op==34){swap(NM[x.a],NM[x.b]);swap(NI[x.a],NI[x.b]);}else{Term t{NM[x.a],NM[x.b],NI[x.t]};B a=nin,b=nout;uni(a,t.a);uni(a,t.b);uni(b,t.w);assert(!overlap(a,b));nin=a;nout=b;nts.push_back(t);}
 assert(fullmap(NM,nts)==fullmap(M,ts));proofs++;
 patches.push_back({lo,lo+g.size(),move(best),L(paid),bestpaid,ellipse});if(ellipse)elliptic_selected++;
}
void putgate(ofstream&f,Gate g){f.put(char(g.op));for(U v:{g.a,g.b,g.t,g.bit,g.cond})f.write((char*)&v,4);}
void selftest(string path){
 loadseeds(path);mt19937_64 rng(202611300934);
 auto check=[&](const vector<Gate>&g){size_t old=patches.size();inspect(0,g);if(patches.size()==old)return;auto&p=patches.back();assert(p.lo==0&&p.hi==g.size());
  for(int test=0;test<16;test++){array<L,900>a,b;for(auto&v:a)v=rng();b=a;auto run=[](auto&q,const vector<Gate>&v){for(auto x:v)if(x.op==33)q[x.b]^=q[x.a];else if(x.op==34)swap(q[x.a],q[x.b]);else q[x.t]^=q[x.a]&q[x.b];};run(a,g);run(b,p.g);assert(a==b);}
 };
 check({ccx(0,1,20),cx(0,1),ccx(0,1,20),cx(0,1)});assert(patches.size()==1&&patches[0].newpaid==0);
 check({ccx(0,1,20),ccx(0,2,21),cx(20,21),ccx(1,2,20),cx(20,21)});assert(patches.size()==2&&patches.back().newpaid==2);
 check({ccx(0,1,20),cx(0,1),ccx(0,1,21),cx(0,1)});assert(patches.size()==3&&patches.back().newpaid==1);
 vector<Gate>worst;for(auto&seed:seeds){vector<Term>ts;for(auto e:seed){Term t;for(int i=0;i<12;i++){if(e.a>>i&1)t.a.set(i);if(e.b>>i&1)t.b.set(12+i);if(e.w>>i&1)t.w.set(24+i);}ts.push_back(t);}auto v=emit_terms(ts);if(v.size()>worst.size())worst=move(v);}
 check(worst);assert(field_matches>0&&elliptic_selected>0);cout<<"selftest: exact-map identities, 1024 arbitrary dirty-register lanes per replacement, and elliptic field-isomorphism replacement PASS\n";
}
int main(int argc,char**argv){if(argc==3&&string(argv[1])=="selftest"){selftest(argv[2]);return 0;}assert(argc==5);loadseeds(argv[2]);Reader r(argv[1]);assert(r.Q==900&&r.counts[0]==495745960);vector<Gate>segment;L start=0;
 for(L i=0;i<r.counts[0];i++){Gate g=r.read(i);if(allowed(g)){if(segment.empty())start=i;segment.push_back(g);if(segment.size()>=12000){inspect(start,segment);segment.clear();}}else if(!segment.empty()){inspect(start,segment);segment.clear();}}
 if(!segment.empty())inspect(start,segment);
 ofstream f(argv[3],ios::binary);f.write("QBR90001",8);L n=patches.size();f.write((char*)&n,8);int64_t delta=0;L paid_saved=0;for(auto&p:patches){f.write((char*)&p.lo,8);f.write((char*)&p.hi,8);L len=p.g.size();f.write((char*)&len,8);for(auto g:p.g)putgate(f,g);delta+=int64_t(p.hi-p.lo)-int64_t(len);paid_saved+=p.oldpaid-p.newpaid;}
 ofstream o(argv[4]);o<<"{\"source_raw_sha256\":\"233ab1f8696576cc77e1d5cf56e1a78ac491cb8250c364c65bf45ef48a1be432\",\"segments\":"<<segments<<",\"compatible\":"<<compatible<<",\"inspected_paid_with_recursive_recounts\":"<<inspected_paid<<",\"field_matches\":"<<field_matches<<",\"elliptic_selected\":"<<elliptic_selected<<",\"patches\":"<<n<<",\"exact_map_proofs\":"<<proofs<<",\"instructions_saved\":"<<delta<<",\"static_paid_saved\":"<<paid_saved<<",\"segment_paid_histogram\":{";bool comma=false;for(auto[k,v]:hist){if(comma)o<<",";comma=true;o<<"\""<<k<<"\":"<<v;}o<<"}}\n";assert(f&&o);
}
