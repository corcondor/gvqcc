// SPDX-License-Identifier: Apache-2.0
#include "native.hpp"
struct Backward {
    Reader &r; array<L,12> pos{};
    explicit Backward(Reader &reader):r(reader){for(int i=2;i<=9;i++)pos[i]=r.P[i].len/4;}
    U take(int i){U value;assert(pos[i]);memcpy(&value,r.P[i].ptr+4*--pos[i],4);return value;}
    Gate read(L i){Gate g;g.op=r.P[1].ptr[i];int n=(g.op&48)>>4;
        if(n==3){g.a=take(2);g.b=take(3);g.t=take(4);}
        else if(n==2){g.a=take(5);g.b=take(6);}else if(n==1)g.a=take(7);
        if(g.op&64)g.bit=take(8); if(g.op&128)g.cond=take(9); return g;}
};
bool can_guard(unsigned op){
    switch(op){case 16:case 17:case 32:case 33:case 34:case 48:case 49:
    case 50:case 64:case 65:case 66:return true;default:return false;}
}
int main(int argc,char**argv){
    if(argc!=3)return 2;Reader r(argv[1]);Backward rev(r);
    // Preserve all final bits, including private registers.
    vector<unsigned char> live(r.B,1);
    vector<bool> drop(r.counts[0]);vector<vector<U>> killed;
    vector<bool> active;vector<L> closing;
    L dead=0,empty=0;
    auto kill=[&](U dest){if(!live[dest])return;live[dest]=0;if(!killed.empty())killed.back().push_back(dest);};
    for(L i=r.counts[0];i-->0;){
        Gate g=rev.read(i);U op=g.op&127;
        if(g.op==1){killed.emplace_back();active.push_back(false);closing.push_back(i);continue;}
        if(g.op==129){
            assert(!active.empty());
            for(U dest:killed.back())live[dest]=1;
            bool used=active.back();if(used)live.at(g.cond)=1;
            else{drop[i]=drop[closing.back()]=true;empty++;}
            killed.pop_back();active.pop_back();closing.pop_back();
            if(used&&!active.empty())active.back()=true;continue;
        }
        bool classical=(op==64||op==65||op==66);
        if(classical&&!live.at(g.bit)){drop[i]=true;dead++;continue;}
        if(!(g.op&128)&&(op==64||op==65||op==80))kill(g.bit);
        if(g.op&128)live.at(g.cond)=1;
        if(!active.empty())active.back()=true;
    }
    assert(active.empty());
    // For never-read initial private storage KickMix uses zero initialization.
    // This pass deliberately assumes arbitrary initial bits instead.
    Writer w(r,r.B);deque<Gate> buf;L fused=0;
    for(L i=0;i<r.counts[0];i++){auto g=r.read(i);if(drop[i])continue;buf.push_back(g);
      if(buf.size()<3)continue;
      if(buf[0].op==129&&can_guard(buf[1].op)&&buf[2].op==1){
        auto h=buf[1];h.op|=128;h.cond=buf[0].cond;w.put(h);buf.clear();fused++;
      }else{w.put(buf.front());buf.pop_front();}
    }
    for(auto g:buf)w.put(g);
    assert(r.counts[1]==w.a[2].size());
    w.write(argv[2]);cout<<"old "<<r.counts[0]<<" new "<<w.ops.size()<<" dead_writes "<<dead<<" empty_blocks "<<empty<<" direct_guards "<<fused<<endl;
}
