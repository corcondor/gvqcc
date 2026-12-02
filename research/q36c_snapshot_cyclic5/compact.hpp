#pragma once
// Gate-level Boolean transducer. Input scope guards are latched on entry.
// t <- (g ? c : t) = ((t xor c) & !g) xor c.
// Require t does not occur in the two controls; otherwise reject.
struct Ev {Op o;bool capture=false;};
struct Compact {
 deque<Ev> q; u64 one=0,two=0,other=0;
 function<void(Op)> out;function<void()> cap;
 Compact(function<void(Op)> f,function<void()> c):out(f),cap(c){}
 static bool push(Op o){return o.k==1&&o.c;}
 static bool pop(Op o){return o.k==1&&!o.c;}
 static bool cls(Op o){return o.k>=64&&o.k<=66;}
 bool event(int k){return !q[k].capture;}
 void drain(bool all=false){while(q.size()>=4|| (all&&!q.empty())){
  if(q.front().capture){cap();q.pop_front();continue;}
  if(q.size()>=4&&event(1)&&event(2)&&event(3)){
   auto g=q[0].o,a=q[1].o,b=q[2].o,z=q[3].o;
   if(push(g)&&pop(z)&&a.k==64&&!a.c&&b.k==66&&b.c&&a.bit==b.bit&&(g.g&0x7fffffff)!=a.bit&&(b.g&0x7fffffff)!=a.bit){
    out(b);a.c=true;a.g=g.g;out(a);out(b);for(int j=0;j<4;j++)q.pop_front();two++;continue;
   }
  }
  if(q.size()>=3&&event(1)&&event(2)){
   auto g=q[0].o,a=q[1].o,z=q[2].o;
   if(push(g)&&pop(z)&&cls(a)&&!a.c){a.c=true;a.g=g.g;out(a);for(int j=0;j<3;j++)q.pop_front();one++;continue;}
  }
  out(q.front().o);q.pop_front();other++;
 }}
 void add(Op o){q.push_back({o,false});drain();}
 void capture(){q.push_back({{},true});drain();}
 void finish(){drain(true);assert(q.empty());}
};
