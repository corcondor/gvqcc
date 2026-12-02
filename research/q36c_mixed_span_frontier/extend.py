# SPDX-License-Identifier: Apache-2.0
"""Extend pinned #551 exact affine retirement to mixed classical/quantum spans."""
from pathlib import Path
import sys
p=Path(sys.argv[1])
s=p.read_text()
def replace(old,new):
    global s
    assert s.count(old)==1,old
    s=s.replace(old,new)
replace("vector<F>q,b;", "vector<F>q,b; deque<u32> recent;")
replace("bool solve(Event&e){","bool solveQuantum(Event&e){")
replace("if(!e.paid&&v.size()>4)return false;", "if(!e.paid&&v.size()>4&&!(e.i>=92141531&&e.i<92889261))return false;")
replace(" void scan(){",''' // The classical inputs are ordinary existing bits, not new randomness.
 // Exclude every bit whose current HMR version is eligible for retirement,
 // so no new erase can depend on another erased coin. Original use audit
 // rejects any retired coin used by a non-diagonal classical update.
 bool solve(Event&e){
  if(solveQuantum(e))return true;
  if(!e.paid&&!(e.i>=92141531&&e.i<92889261))return false;
  vector<u32> ids;set<u32> seen;
  for(auto it=recent.rbegin();it!=recent.rend()&&ids.size()<256;it++)
   if(last[*it]<0&&*it!=e.bit&&!b[*it].empty()&&seen.insert(*it).second)ids.push_back(*it);
  using C=bitset<1157>;
  map<u32,pair<F,C>> rows;
  auto reduce=[&](F&f,C&c){
   while(!f.empty()){
    auto it=rows.find(f.back());if(it==rows.end())break;
    f=xo(f,it->second.first);c^=it->second.second;
    if(f.size()>4096||c.count()>256)return false;
   }return true;
  };
  auto form=[&](u32 j)->F{return j<900?q[j]:j==900?one:b[ids[j-901]];};
  for(u32 j=0;j<901+ids.size();j++){
   if(j==e.q)continue;
   F f=form(j);C c;c.set(j);
   if(reduce(f,c)&&!f.empty()){auto pivot=f.back();rows.emplace(pivot,make_pair(move(f),c));}
  }
  F v=q[e.q];C c;if(!reduce(v,c)||!v.empty()||c.count()>96)return false;
  F check;vector<KOp> erase;u32 classical=0;
  for(u32 j=0;j<901+ids.size();j++)if(c[j]){
   check=xo(check,form(j));
   if(j<900)erase.push_back(plain(OP_CX,j,e.q));
   else if(j==900)erase.push_back(plain(OP_X,e.q));
   else {
    assert(last[ids[j-901]]<0&&ids[j-901]!=e.bit);
    erase.push_back(withcond(plain(OP_X,e.q),ids[j-901]));classical++;
   }
  }
  assert(check==q[e.q]);
  if(!classical)return false; // quantum-only solve is separately audited
  e.erase=move(erase);
  cout<<"MIXED_SPAN "<<e.i<<" controls "<<classical<<" gates "<<e.erase.size()<<"\n";
  return true;
 }
 void scan(){'''.replace('<<"\n";','<<"\\n";'))
replace("if(bwrite(op)){last[o.bit]=-1;if(hi!=hmr.end())last[o.bit]=hi->second;}", "if(bwrite(op)){last[o.bit]=-1;if(hi!=hmr.end())last[o.bit]=hi->second;recent.push_back(o.bit);if(recent.size()>4096)recent.pop_front();}")
p.write_text(s)
