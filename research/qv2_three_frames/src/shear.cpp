// SPDX-License-Identifier: Apache-2.0
// Synthesize a shear y += Mx on disjoint physical registers with XORs.
// Each source accumulator is restored before its next use outside the group.
#include "native.hpp"
using Edge=pair<U,U>; using Edges=vector<Edge>;
Edges grouped(const Edges& old, unsigned width,bool dual){
    vector<U> controls;controls.reserve(old.size());
    for(auto [a,b]:old)controls.push_back(dual?b:a);
    sort(controls.begin(),controls.end());controls.erase(unique(controls.begin(),controls.end()),controls.end());
    vector<tuple<U,U,U>> entries;entries.reserve(old.size());
    for(auto [a,b]:old){
        if(dual)swap(a,b);
        U pos=lower_bound(controls.begin(),controls.end(),a)-controls.begin();
        entries.emplace_back(pos/width,b,1u<<(pos%width));
    }
    sort(entries.begin(),entries.end());vector<tuple<U,U,U>> rows;rows.reserve(entries.size());
    for(size_t i=0;i<entries.size();){
        auto [group,target,mask]=entries[i++];while(i<entries.size()&&get<0>(entries[i])==group&&get<1>(entries[i])==target)mask^=get<2>(entries[i++]);
        if(mask)rows.emplace_back(group,mask,target);
    }
    sort(rows.begin(),rows.end());Edges out;
    for(size_t i=0;i<rows.size();){
        auto [group,mask,target]=rows[i];size_t j=i+1;
        while(j<rows.size()&&get<0>(rows[j])==group&&get<1>(rows[j])==mask)++j;
        U anchor=controls[group*width+__builtin_ctz(mask)];
        auto build=[&](){for(U k=mask&(mask-1);k;k&=k-1)out.emplace_back(controls[group*width+__builtin_ctz(k)],anchor);};
        if(j-i>=3){build();for(size_t e=i;e<j;e++)out.emplace_back(anchor,get<2>(rows[e]));build();}
        else for(size_t e=i;e<j;e++)for(U k=mask;k;k&=k-1)out.emplace_back(controls[group*width+__builtin_ctz(k)],get<2>(rows[e]));
        i=j;
    }
    if(dual){reverse(out.begin(),out.end());for(auto&[a,b]:out)swap(a,b);}
    return out;
}
int main(int argc,char**argv){
    if(argc!=3)return 2;Reader r(argv[1]);Writer w(r,r.B);
    vector<unsigned char> role(max(r.Q,r.B));Edges block;
    int opcode=0;L saved=0,changed=0;
    auto flush=[&](){
      if(block.empty())return;
      Edges best=block;
      if(block.size()>=12){
        for(bool dual:{false,true})for(unsigned span:{4u,8u}){
            auto attempt=grouped(block,span,dual);if(attempt.size()<best.size())best=move(attempt);
        }
      }
      for(auto [a,b]:best){Gate g{};g.op=opcode;if(opcode==33){g.a=a;g.b=b;}else{g.cond=a;g.bit=b;}w.put(g);}
      for(auto [a,b]:block){role[a]=0;role[b]=0;}
      saved+=block.size()-best.size();changed+=block.size()!=best.size();block.clear();
    };
    for(L i=0;i<r.counts[0];i++){auto g=r.read(i);
        if(g.op!=194&&g.op!=33){flush();w.put(g);continue;}
        U a=g.op==33?g.a:g.cond,b=g.op==33?g.b:g.bit;
        if(a==b){flush();w.put(g);continue;}
        if(g.op!=opcode||role[a]==2||role[b]==1||block.size()>=32768)flush();
        opcode=g.op;role[a]=1;role[b]=2;block.emplace_back(a,b);
    }flush();
    assert(r.counts[0]==w.ops.size()+saved&&r.counts[1]==w.a[2].size());
    w.write(argv[2]);cout<<"changed "<<changed<<" saved "<<saved<<" ops "<<w.ops.size()<<endl;
}
