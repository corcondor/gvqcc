#pragma once
#include "native.hpp"
// Values 0,1,2 (unknown); frames track mutations so conditional joins
// are exact as an overapproximation, without copying the whole state.
struct Abstract {
 static constexpr uint8_t Ukn=2;
 struct Frame{int mode;size_t start;};
 struct Undo{U id; uint8_t val; U stamp;};
 vector<uint8_t> v;vector<U> mark;vector<Frame> f;vector<Undo> log;U nq;
 Abstract(U Q,U B):v(Q+B,Ukn),mark(Q+B),nq(Q){f.push_back({1,0});}
 static uint8_t neg(uint8_t x){return x==2?2:x^1;}
 static uint8_t land(uint8_t a,uint8_t b){if(a==0||b==0)return 0;if(a==1&&b==1)return 1;return 2;}
 static uint8_t xorr(uint8_t a,uint8_t b){return a==2||b==2?2:a^b;}
 uint8_t cond(U x)const{assert((x&0x7fffffff)<v.size()-nq);auto a=v[nq+(x&0x7fffffff)];return x>>31?neg(a):a;}
 void set(U id,uint8_t x){assert(id<v.size());if(v[id]==x)return;U d=f.size()-1;if(d&&mark[id]!=d){log.push_back({id,v[id],mark[id]});mark[id]=d;}v[id]=x;}
 void assign(U id,uint8_t x,uint8_t c){if(c==0)return;if(c==2&&v[id]!=x)x=2;set(id,x);}
 void enter(U c){auto a=f.back().mode==0?0:cond(c);f.push_back({a,log.size()});if(a==2)set(nq+(c&0x7fffffff),c>>31?0:1);}
 void exit(){assert(f.size()>1);Frame a=f.back();vector<pair<U,uint8_t>> merged;merged.reserve(log.size()-a.start);while(log.size()>a.start){auto t=log.back();log.pop_back();uint8_t x=v[t.id];v[t.id]=t.val;mark[t.id]=t.stamp;uint8_t y=a.mode==1?x:a.mode==2&&x!=t.val?2:t.val;if(y!=t.val)merged.emplace_back(t.id,y);}f.pop_back();for(auto [id,x]:merged)set(id,x);}
 optional<Gate> step(Gate g){int t=g.op&127;if(g.op==129){enter(g.cond);return g;}if(g.op==1){exit();return g;}if(f.back().mode==0)return g;
 uint8_t c=(g.op&128)?cond(g.cond):1;
 if(t==80){assign(g.a,0,c);assign(nq+g.bit,2,c);return g;}
 if(t==18){assign(g.a,0,c);return g;}
 if(c==0)return nullopt;
 Gate h=g; if(c==1){h.op=t;h.cond=0;}
 auto gate=[&](int op,U a=0,U b=0,U z=0){h.op=op|(c==2?128:0);h.a=a;h.b=b;h.t=z;};
 if(t>=64&&t<=66){U id=nq+g.bit;uint8_t x=v[id];if(t==64||t==65){uint8_t val=t-64;if(x==val)return nullopt;assign(id,val,c);return h;}
 if((g.op&128)&&(g.cond&0x7fffffff)==g.bit){uint8_t val=g.cond>>31?1:0;h.op=64+val;h.cond=0;set(id,val);return h;}
 assign(id,neg(x),c);return h;}
 auto flip=[&](U id,uint8_t x){assign(id,xorr(v[id],x),c);};
 switch(t){case 0:return h;case 16:case 32:case 48:{array<U,3> a={g.a,g.b,g.t};int n=(t>>4)&3,j=0;for(int i=0;i<n;i++){if(v[a[i]]==0)return nullopt;if(v[a[i]]==2)a[j++]=a[i];}gate(j<<4,a[0],a[1],a[2]);return h;}
 case 17:flip(g.a,1);return h;case 18:if(v[g.a]==0)return nullopt;assign(g.a,0,c);return h;
 case 33:if(v[g.a]==0)return nullopt;if(v[g.a]==1)gate(17,g.b);flip(g.b,v[g.a]);return h;
 case 34:{auto a=v[g.a],b=v[g.b];if(g.a==g.b||(a!=2&&a==b))return nullopt;assign(g.a,b,c);assign(g.b,a,c);return h;}
 case 49:{auto a=v[g.a],b=v[g.b];auto p=land(a,b);if(p==0)return nullopt;if(p==1)gate(17,g.t);else if(a==1||b==1)gate(33,a==1?g.b:g.a,g.t);flip(g.t,p);return h;}
 case 50:{auto a=v[g.a],b=v[g.b],d=v[g.t];if(a==0||g.b==g.t||(b!=2&&b==d))return nullopt;if(a==1)gate(34,g.b,g.t);uint8_t ac=land(a,c);assign(g.b,d,ac);assign(g.t,b,ac);return h;}
 default:cerr<<"unsupported "<<t<<'\n';abort();}
 }
};
