// Exact hash-pinned port of three previously published temporal-product ledger
// identities plus a new backward path-sensitive classical-store liveness pass.
#include "native.hpp"
struct Plan{L a,b,m;U coin,cache,u,v,t,x,y,z;};
const array<Plan,3> plans={{{138738056,138914875,138914862,49187,532,50,145,23,50,64,406},{139316914,139436790,139436773,49519,532,283,262,427,262,397,326},{139836553,139989129,139989110,49187,532,490,448,832,467,521,68}}};
Gate patch_gate(Gate g,L i){for(auto p:plans)if(i==p.b){assert(g==Gate({49,p.x,p.y,p.z,0,0}));return Gate({160,p.x,p.y,0,0,p.coin});}return g;}
struct Back{Reader&r;L idx[12]={};Back(Reader&x):r(x){for(int k=2;k<=9;k++)idx[k]=r.P[k].len/4;}U get(int i){assert(idx[i]>0);U x;memcpy(&x,r.P[i].ptr+4*--idx[i],4);return x;}Gate read(L i){Gate g;g.op=(unsigned char)r.P[1].ptr[i];int n=(g.op&48)>>4,base=g.op&127;if(n==3){g.a=get(2);g.b=get(3);g.t=get(4);}else if(n==2){g.a=get(5);g.b=get(6);}else if(n==1)g.a=get(7);if((g.op&64)&&base!=6&&base!=7)g.bit=get(8);if(g.op&128)g.cond=get(9);return g;}};
int main(int argc,char**argv){assert(argc==3);Reader r(argv[1]);assert(r.Q==900&&r.counts[0]==159078348);L N=r.counts[0];vector<unsigned char> dead(N);L eliminated[256]={};vector<U> depth;
 // At reverse POP, save the liveness of the skipped branch. Within the
 // active branch an unguarded overwrite kills the old value. At PUSH,
 // merge both successors and mark the condition as read.
 vector<L> live((r.B+63)/64,~0ULL);vector<vector<L>> stack;size_t maxdepth=0;
 auto get=[&](U b){assert(b<r.B);return bool(live[b/64]>>(b%64)&1);};auto mark=[&](U b){assert(b<r.B);live[b/64]|=1ULL<<(b%64);};auto kill=[&](U b){assert(b<r.B);live[b/64]&=~(1ULL<<(b%64));};
 Back back(r);for(L j=N;j>0;){L i=--j;Gate g=patch_gate(back.read(i),i);unsigned base=g.op&127;bool guarded=g.op&128;
 if(g.op==1){stack.push_back(live);maxdepth=max(maxdepth,stack.size());continue;}
 if(g.op==129){assert(!stack.empty());for(size_t k=0;k<live.size();k++)live[k]|=stack.back()[k];stack.pop_back();mark(g.cond&0x7fffffff);continue;}
 if(base==64||base==65||base==66){if(!get(g.bit)){dead[i]=1;eliminated[g.op]++;continue;}if(base!=66&&!guarded)kill(g.bit);}
 else if(base==80){if(!guarded)kill(g.bit);}
 else if((g.op&64)&&base!=6&&base!=7)mark(g.bit); // fail conservative for any other bit operand
 if(guarded)mark(g.cond&0x7fffffff);
 }
 assert(stack.empty());for(int k=2;k<=9;k++)assert(back.idx[k]==0);L removed=0;for(int k=0;k<256;k++)if(eliminated[k]){cout<<"removed opcode "<<k<<" count "<<eliminated[k]<<'\n';removed+=eliminated[k];}cout<<"total_dead="<<removed<<" max_scope="<<maxdepth<<endl;
 // Verify the three transport plans on actual operand streams. Track the
 // coefficient of the cached product in every wire, across nested guards.
 bitset<900> D4;int depth4=-1;int hits4=0;int levels=0;array<int,3> startDepth{};array<bitset<900>,3>D;array<int,3> hits{};array<int,3> measurements{};L oldpaid=0,newpaid=0,oldhmr=0,newhmr=0,oldops=N;
 Writer w(r,r.B);auto emit=[&](Gate g){w.put(g);int b=g.op&127;if(b==48||b==49||b==50)newpaid++;if(b==80)newhmr++;};
 for(L i=0;i<N;i++){Gate g=r.read(i);int op=g.op&127;if(op==48||op==49||op==50)oldpaid++;if(op==80)oldhmr++;
 for(int k=0;k<3;k++){auto p=plans[k];if(i==p.a){assert(g==Gate({49,p.u,p.v,p.t,0,0}));startDepth[k]=levels;D[k].set(p.cache);hits[k]++;}else if(i>p.a&&i<p.b){auto&d=D[k];bool guard=(levels>startDepth[k])||(g.op&128);switch(op){case 1:assert(g.op==129||levels>startDepth[k]);break;case 17:case 0:break;case 33:if(guard)assert(!d[g.a]);else d[g.b]=d[g.a]^d[g.b];break;case 34:if(guard)assert(d[g.a]==d[g.b]);else{bool v=d[g.a];d[g.a]=d[g.b];d[g.b]=v;}break;case 49:assert(!d[g.a]&&!d[g.b]);break;case 50:assert(!d[g.a]&&d[g.b]==d[g.t]);break;case 16:assert(!d[g.a]);break;case 32:assert(!d[g.a]&&!d[g.b]);break;case 48:assert(!d[g.a]&&!d[g.b]&&!d[g.t]);break;case 18:assert(!d[g.a]);break;case 80:if(d[g.a]){assert(i==p.m&&!guard&&g.a==p.cache&&g.bit==p.coin);d.reset(g.a);measurements[k]++;}break;case 64:case 65:case 66:break;default:assert(false);}if(i>p.m&&(g.op&64)&&op!=6&&op!=7)assert(g.bit!=p.coin);}
 else if(i==p.b){assert(levels==startDepth[k]&&D[k].count()==1&&D[k][p.z]&&measurements[k]==1);hits[k]++;}}
 if(i==140416775){assert(g==Gate({49,682,647,632,0,0}));depth4=levels;D4.set(298);hits4++;}
 if(i>140416775&&i<140445984){auto&d=D4;bool guard=(levels>depth4)||(g.op&128);switch(op){case 1:assert(g.op==129||levels>depth4);break;case 17:case 0:break;case 33:if(guard)assert(!d[g.a]);else d[g.b]=d[g.a]^d[g.b];break;case 34:if(guard)assert(d[g.a]==d[g.b]);else{bool v=d[g.a];d[g.a]=d[g.b];d[g.b]=v;}break;case 49:assert(!d[g.a]&&!d[g.b]);break;case 50:assert(!d[g.a]&&d[g.b]==d[g.t]);break;case 16:case 18:case 80:assert(!d[g.a]);break;case 32:assert(!d[g.a]&&!d[g.b]);break;case 48:assert(!d[g.a]&&!d[g.b]&&!d[g.t]);break;case 64:case 65:case 66:break;default:assert(false);}}
 if(i==140445984){assert(g==Gate({49,682,577,530,0,0})&&levels==depth4&&D4.count()==2&&D4[298]&&D4[378]);hits4++;}
 if(g.op==129)levels++;if(g.op==1)levels--;assert(levels>=0);
 if(dead[i])continue;
 if(i==140416775){emit(Gate({33,632,298,0,0,0}));emit(g);emit(Gate({33,632,298,0,0,0}));continue;}
 if(i==140445984){emit(Gate({33,378,530,0,0,0}));emit(Gate({33,530,298,0,0,0}));emit(Gate({33,530,378,0,0,0}));continue;}
 bool replaced=false;for(auto p:plans)if(i==p.a){emit(Gate({33,p.t,p.cache,0,0,0}));emit(g);emit(Gate({33,p.t,p.cache,0,0,0}));replaced=true;}if(!replaced)emit(patch_gate(g,i));
 }
 assert(levels==0);for(int k=0;k<3;k++)assert(hits[k]==2);assert(hits4==2&&oldpaid-newpaid==4&&oldhmr==newhmr);assert(w.ops.size()==N-removed+10);w.write(argv[2]);cout<<"old_ops="<<N<<" new_ops="<<w.ops.size()<<" old_paid="<<oldpaid<<" new_paid="<<newpaid<<" HMR="<<oldhmr<<" Q="<<r.Q<<" B="<<r.B<<endl;
}
