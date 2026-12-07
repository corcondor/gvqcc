// SPDX-License-Identifier: Apache-2.0
#include "native.hpp"
// In a lexicographic comparison each differing bit sets out to a. Borrow b
// to hold a XOR b only if the original temporary is overwritten immediately.
bool admissible(const deque<Gate>& x) {
  static const array<U,8> ops={64,194,194,129,64,193,1,64};
  for(size_t i=0;i<8;i++)if(x[i].op!=ops[i])return false;
  U t=x[0].bit,a=x[1].cond,b=x[2].cond,y=x[4].bit;
  return x[1].bit==t && x[2].bit==t && x[3].cond==t && x[5].cond==a &&
      x[5].bit==y && x[7].bit==t && a!=b&&a!=t&&a!=y&&b!=t&&b!=y&&t!=y;
}
int main(int argc,char**argv){
  if(argc!=3)return 2;Reader r(argv[1]);Writer w(r,r.B);deque<Gate> q;L matches=0;
  for(L i=0;i<r.counts[0];i++){q.push_back(r.read(i));if(q.size()<8)continue;
    if(!admissible(q)){w.put(q.front());q.pop_front();continue;}
    Gate mix=q[1];mix.bit=q[2].cond;
    w.put(mix);Gate guard=q[3];guard.cond=mix.bit;w.put(guard);
    w.put(q[4]);w.put(q[5]);w.put(q[6]);w.put(mix);
    for(int j=0;j<7;j++)q.pop_front();matches++;
  }
  for(auto g:q)w.put(g);assert(w.ops.size()+matches==r.counts[0]);w.write(argv[2]);
  cout<<"borrowed comparison cells "<<matches<<" remaining "<<w.ops.size()<<endl;
}
