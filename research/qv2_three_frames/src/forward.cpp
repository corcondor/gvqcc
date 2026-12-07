// SPDX-License-Identifier: Apache-2.0
// Remove only classical writes proven redundant, or dead on every path.
#include "kit/native.hpp"
struct Reverse {
    Reader& r; L idx[12]{};
    Reverse(Reader& r):r(r){for(int j=2;j<=9;j++)idx[j]=r.P[j].len/4;}
    U get(int j){assert(idx[j]);U v;memcpy(&v,r.P[j].ptr+4*--idx[j],4);return v;}
    Gate read(L i){Gate g;g.op=(unsigned char)r.P[1].ptr[i];unsigned n=(g.op>>4)&3;
        if(n==1)g.a=get(7);if(n==2){g.a=get(5);g.b=get(6);}if(n==3){g.a=get(2);g.b=get(3);g.t=get(4);}
        if(g.op&64)g.bit=get(8);if(g.op&128)g.cond=get(9);return g;}
};
constexpr int UNKNOWN=2;
struct Undo {
    vector<unsigned char> value;vector<int> version;
    struct Change{U bit;int value,version;};vector<vector<Change>> frames;
    explicit Undo(U size,int init):value(size,init),version(size,-1){}
    void write(U bit,int v){if(value[bit]==v)return;
        int d=frames.size();if(d&&version[bit]!=d){frames.back().push_back({bit,value[bit],version[bit]});version[bit]=d;}
        value[bit]=v;}
    void push(){frames.emplace_back();}
    template<class Fn> void join(Fn f){auto s=move(frames.back());frames.pop_back();for(auto e:s){
        int v=f(value[e.bit],e.value);value[e.bit]=e.value;version[e.bit]=e.version;write(e.bit,v);}}
};
int main(int ac,char**av){
    if(ac!=3)return 2;Reader r(av[1]);L n=r.counts[0];vector<bool> omit(n);Undo live(r.B,1);
    Reverse rev(r);L dead=0,noop=0,empty=0;auto bit=[](U c){return c&0x7fffffff;};
    for(L i=n;i-->0;){auto g=rev.read(i);int op=g.op&127;
        if(g.op==1){live.push();continue;}
        if(g.op==129){live.join([](int inside,int outside){return inside||outside;});live.write(bit(g.cond),1);continue;}
        if(op>=64&&op<=66){if(!live.value[g.bit]){omit[i]=true;dead++;continue;}
            if(op!=66&&!(g.op&128))live.write(g.bit,0);}
        if(g.op&128)live.write(bit(g.cond),1);
    }assert(live.frames.empty());
    // Initialize all bits as unknown. This permits arbitrary initial private bits.
    Undo known(r.B,UNKNOWN);vector<int> scopes;int disabled=0;auto guard=[&](U c){
        int v=known.value[bit(c)];return v==UNKNOWN?v:v^(c>>31);};
    vector<pair<L,bool>> span;
    for(L i=0;i<n;i++){
        auto g=r.read(i);int k=g.op&127;
        if(g.op==129){int s=disabled?0:guard(g.cond);scopes.push_back(s);disabled+=(s==0);known.push();
            if(s==UNKNOWN)known.write(bit(g.cond),1^(g.cond>>31));span.emplace_back(i,true);continue;}
        if(g.op==1){int s=scopes.back();scopes.pop_back();disabled-=(s==0);
            known.join([&](int taken,int before){return s==0?before:s==1?taken:taken==before?taken:UNKNOWN;});
            auto [start,prune]=span.back();span.pop_back();if(prune){omit[start]=omit[i]=true;empty++;}else if(!span.empty())span.back().second=false;
            continue;}
        if(omit[i])continue;
        bool direct=g.op&128;int enabled=disabled?0:(direct?guard(g.cond):1);
        if(k==64||k==65||k==66){int old=known.value[g.bit],v=k==64?0:k==65?1:old==UNKNOWN?UNKNOWN:old^1;
            int trueOld=old;if(direct&&g.bit==bit(g.cond))trueOld=1^(g.cond>>31);
            if(!enabled||(k!=66&&trueOld==v)){omit[i]=true;noop++;continue;}
            if(direct&&g.bit==bit(g.cond)&&k==66)v=g.cond>>31; // cond bit becomes the initial false-case value
            known.write(g.bit,enabled==1||(direct&&g.bit==bit(g.cond))?v:v==old?v:UNKNOWN);
        }else if(k==80&&enabled){known.write(g.bit,UNKNOWN);}
        if(!span.empty())span.back().second=false;
    }assert(scopes.empty()&&known.frames.empty());cout<<"old_ops "<<n<<" classical_dead "<<dead<<" classical_noop "<<noop<<" empty_if "<<empty<<" new_ops "<<(n-dead-noop-2*empty)<<endl;
    if(string(av[2])=="-")return 0;
    r.reset();Writer w(r,r.B);for(L i=0;i<n;i++){auto g=r.read(i);if(!omit[i])w.put(g);}
    assert(w.ops.size()==n-dead-noop-2*empty);assert(w.a[2].size()==r.counts[1]);w.write(av[2]);
}
