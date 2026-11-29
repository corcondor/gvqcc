#include "native.hpp"
using F=bitset<901>;constexpr int C=900;F unit(U x){F f;f.set(x);return f;}
struct Cand{L at;array<F,3> f;U cond;bool guarded;};
struct Hit{L from,to;vector<Gate> pre,post;};
int op(Gate g){return g.op&127;}
void xf(F&f,Gate g){int k=op(g);if(k==17){if(f[g.a])f.flip(C);}else if(k==33){if(f[g.b])f.flip(g.a);}else if(k==34){bool a=f[g.a],b=f[g.b];f[g.a]=b;f[g.b]=a;}}
bool affected(Cand const&c,U t){return c.f[0][t]||c.f[1][t]||c.f[2][t];}
bool enabled(Cand const&c,Gate g){return !(g.op&128)||(c.guarded&&g.cond==c.cond);}
F linear(F f){f.reset(C);return f;}
// exact commuting test for a CCX across product of three affine forms.
bool invariant(Cand const&c,Gate g){if(!affected(c,g.t))return true;array<F,5>fs={unit(g.a),unit(g.b),c.f[0],c.f[1],c.f[2]};
 vector<pair<F,bool>> basis;for(int x=0;x<8;x++){basis.clear();bool ok=true;for(int i=0;i<5;i++){F f=fs[i];bool v=(i<2?1:((x>>(i-2))&1))^f[C];f.reset(C);for(auto &[z,b]:basis)if(f[z._Find_first()]){f^=z;v^=b;}if(f.none()){if(v){ok=false;break;}}else basis.push_back({f,v});}if(ok){int y=x;for(int j=0;j<3;j++)if(c.f[j][g.t])y^=1<<j;if((x==7)!=(y==7))return false;}}return true;}
Gate phase(int k,U a,U b,Cand const&c){return {(unsigned char)(k|(c.guarded?128:0)),a,b,0,0,c.cond};}
void linearphase(vector<Gate>&gs,F const&f,Cand const&c){for(U i=f._Find_first();i<C;i=f._Find_next(i))gs.push_back(phase(16,i,0,c));if(f[C])gs.push_back(phase(0,0,0,c));}
void quadraticphase(vector<Gate>&gs,F const&f,F const&h,Cand const&c){ // reduce GF2 duplicate pairs
 set<pair<U,U>> terms;auto ins=[&](U a,U b){if(a>b)swap(a,b);auto p=make_pair(a,b);if(!terms.erase(p))terms.insert(p);};
 for(U i=f._Find_first();i<=C;i=f._Find_next(i))for(U j=h._Find_first();j<=C;j=h._Find_next(j))ins(i,j);
 for(auto [a,b]:terms){if(a==C)gs.push_back(phase(0,0,0,c));else if(b==C||a==b)gs.push_back(phase(16,a,0,c));else gs.push_back(phase(32,a,b,c));}}
optional<Hit> match(Cand const&c,Gate g,L at){if(!enabled(c,g)||affected(c,g.t))return {};F a=unit(g.a),b=unit(g.b);array<F,8> span{};for(int z=0;z<8;z++)for(int j=0;j<3;j++)if(z>>j&1)span[z]^=linear(c.f[j]);if(span[7].none())return {}; // rank 3 verified below
 for(int z=1;z<8;z++)if(span[z].none())return {};
 bool ha=false,hb=false;for(auto &z:span){ha|=z==a;hb|=z==b;}if(!ha||!hb)return {};
 F d;for(auto f:c.f){F t=linear(f);if(t!=a&&t!=b&&t!=(a^b)){d=t;break;}}if(d.none()||d[g.t])return {};
 // express original factors in basis (a,b,d,1) and exact ANF of remainder.
 int code[3];for(int j=0;j<3;j++){code[j]=-1;for(int z=0;z<8;z++){F t;if(z&1)t^=a;if(z&2)t^=b;if(z&4)t^=d;if(t==linear(c.f[j]))code[j]=z|(c.f[j][C]?8:0);}assert(code[j]>=0);}
 int v[8];for(int x=0;x<8;x++){int z=1;for(int j=0;j<3;j++)z&=__builtin_parity((x|8)&code[j]);v[x]=z^(x==7);}for(int i=0;i<3;i++)for(int z=0;z<8;z++)if(z>>i&1)v[z]^=v[z^(1<<i)];assert(!v[7]);
 Hit h{c.at,at};array<F,3> forms={a,b,d};if(v[0])h.pre.push_back(phase(0,0,0,c));for(int j=0;j<3;j++)if(v[1<<j])linearphase(h.pre,forms[j],c);for(int j=0;j<3;j++)for(int k=j+1;k<3;k++)if(v[(1<<j)|(1<<k)])quadraticphase(h.pre,forms[j],forms[k],c);
 quadraticphase(h.post,unit(g.t),d,c);h.pre.insert(h.pre.end(),h.post.begin(),h.post.end());return h;}
int main(int argc,char**argv){assert(argc==3);Reader r(argv[1]);vector<Cand>a;vector<Hit>hits;L starts=0,ccx=0,steps=0;int dep=0;for(int k=2;k<=9;k++)r.idx[k]=r.P[k].len/4; auto get=[&](int k){U v;assert(r.idx[k]);memcpy(&v,r.P[k].ptr+4*(--r.idx[k]),4);return v;};for(L ii=r.counts[0];ii;){L i=--ii;Gate g;g.op=(unsigned char)r.P[1].ptr[i];int n=(g.op&48)>>4;int base=g.op&127;if(n==3){g.t=get(4);g.b=get(3);g.a=get(2);}else if(n==2){g.b=get(6);g.a=get(5);}else if(n==1)g.a=get(7);if((g.op&64)&&base!=6&&base!=7)g.bit=get(8);if(g.op&128)g.cond=get(9);int k=op(g);if(g.op==129||g.op==1){a.clear();dep+=(g.op==129?1:-1);continue;}if(k==48){starts++;if(g.a!=g.b&&g.a!=g.t&&g.b!=g.t)a.push_back({i,{unit(g.a),unit(g.b),unit(g.t)},g.cond,bool(g.op&128)});continue;}if(k==49)ccx++;
 if(a.empty())continue;size_t w=0;bool hit=false;for(size_t j=0;j<a.size();j++){auto&c=a[j];bool ok=true;steps++;if(c.at-i>200000)continue;
 if(k==49){auto h=match(c,g,i);if(h){hits.push_back(move(*h));hit=true;break;}ok=invariant(c,g);}
 else if(k==17||k==33||k==34){bool change=affected(c,k==33?g.b:g.a)||(k==34&&affected(c,g.b));if(change){if(!enabled(c,g))ok=false;else for(auto&f:c.f)xf(f,g);}}
 else if(k==50){ok=!affected(c,g.b)&&!affected(c,g.t);}
 else if(k==18||k==80){ok=!affected(c,g.a);if(k==80&&c.guarded&&(c.cond&0x7fffffff)==g.bit)ok=false;}
 else if(k==64||k==65||k==66){ok=!c.guarded||(c.cond&0x7fffffff)!=g.bit;}
 else if(k==0||k==16||k==32){}else ok=false;
 if(ok){if(w!=j)a[w]=move(c);w++;}}
 if(hit){a.clear();continue;}a.resize(w);if(a.size()>256)a.erase(a.begin(),a.end()-256);}
 cerr<<"ops "<<r.counts[0]<<" paid "<<r.counts[1]<<" CCZ "<<starts<<" CCX "<<ccx<<" transport_steps "<<steps<<" hits "<<hits.size()<<"\n";ofstream f(argv[2]);for(auto&h:hits){f<<h.from<<' '<<h.to<<' '<<h.pre.size()<<' '<<h.post.size()<<'\n';for(auto*gs:{&h.pre,&h.post})for(auto g:*gs)f<<int(g.op)<<' '<<g.a<<' '<<g.b<<' '<<g.t<<' '<<g.bit<<' '<<g.cond<<'\n';}}
