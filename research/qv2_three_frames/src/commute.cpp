// SPDX-License-Identifier: Apache-2.0
// Pair self-inverse gates through intervening operations with an exact
// read/write commutation certificate. This pass never moves scopes or HMRs.
#include "native.hpp"
struct Key {U op,a,b,t,cond;auto operator<=>(const Key&)const=default;};
struct Pending {L at,version;};
int main(int ac,char**av){if(ac<2)return 2;Reader r(av[1]);vector<L> writeQ(r.Q),readQ(r.Q),cw(r.B);L fence=0;map<Key,Pending> pending;map<int,L> count;vector<bool> omit(r.counts[0]);L saved=0;
 for(L i=0;i<r.counts[0];i++){
  auto g=r.read(i);int k=g.op&127;L now=i+1;if(k==1){fence=now;continue;}
  if(k==80||k==64||k==65||k==66)cw.at(g.bit)=now;
  if(k==17||k==16||k==32||k==33||k==34||k==48||k==49||k==50){
   array<U,3> rd{},wr{};int nr=0,nw=0;
   if(k==17)wr[nw++]=g.a;
   if(k==16||k==32||k==33||k==48||k==49||k==50)rd[nr++]=g.a;
   if(k==32||k==48||k==49)rd[nr++]=g.b;
   if(k==48)rd[nr++]=g.t;
   if(k==33)wr[nw++]=g.b;
   if(k==49)wr[nw++]=g.t;
   if(k==34){rd[nr++]=g.a;rd[nr++]=g.b;wr[nw++]=g.a;wr[nw++]=g.b;}
   if(k==50){rd[nr++]=g.b;rd[nr++]=g.t;wr[nw++]=g.b;wr[nw++]=g.t;}
   Key key{g.op,g.a,g.b,g.t,g.cond};if(k==32||k==34||k==49){if(key.a>key.b)swap(key.a,key.b);}
   if(k==48){array<U,3>a{key.a,key.b,key.t};sort(a.begin(),a.end());key.a=a[0];key.b=a[1];key.t=a[2];}
   if(k==50&&key.b>key.t)swap(key.b,key.t);
   L last=fence;for(int j=0;j<nr;j++)last=max(last,writeQ[rd[j]]);for(int j=0;j<nw;j++)last=max(last,readQ[wr[j]]);
   auto it=pending.find(key);L version=(g.op&128)?cw.at(g.cond):0;
   if(it!=pending.end()&&it->second.at>=last&&it->second.version==version){
    omit[it->second.at-1]=omit[i]=true;pending.erase(it);count[k]++;saved+=2;
   }else pending[key]={now,version};
   for(int j=0;j<nr;j++)readQ[rd[j]]=now;for(int j=0;j<nw;j++)writeQ[wr[j]]=now;
  }else if(k==18||k==80){writeQ[g.a]=readQ[g.a]=now;}
 }
 for(auto[k,n]:count)cout<<k<<" pairs "<<n<<"\n";cout<<"removed "<<saved<<" remaining "<<r.counts[0]-saved<<endl;
 if(ac==3){Writer w(r,r.B);r.reset();for(L i=0;i<r.counts[0];i++){auto g=r.read(i);if(!omit[i])w.put(g);}w.write(av[2]);}
}
