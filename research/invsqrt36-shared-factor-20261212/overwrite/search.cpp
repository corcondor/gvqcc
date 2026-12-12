#include "core.h"
#include "phase.h"
using LL=long long;
U X[256]; Basis affine(U t){Basis b;b.add(t);for(int i=0;i<7;i++)b.add(t&v[i]);return b;}
int main(){
 prepare();for(int i=0;i<128;i++)X[i]=L[i],X[i+128]=L[i]^M;
 vector<tuple<int,int,int,U>> G;
 for(int a=1;a<256;a++)for(int b=a+1;b<256;b++)if(b<(a^b))for(int j=0;j<2;j++){U P=(L[a]&L[b])^(j?A:0);G.emplace_back(a,b,j,P);}
 Basis ht; 
 phase_columns(ht);
 Projection proj(ht,M); 
 // V is P. Q is the second register. zero is the class of U modulo Q(X).
 // K,Y,W here are affine selector masks, independent of the borrowed q35.
 // Split on Y=0 and on Y=1, then further on K and (W xor e).
 for(int e=0;e<2;e++){
  LL ch=0,hits=0,uh=0,win=0,tests=0,correct=0;
  for(int i=1;i<256;i++)if(i!=128){
   U Y=X[i];
   for(int k=1;k<256;k++)if(k!=128)for(int beta=0;beta<2;beta++){
    U K=X[k],B=beta?A:0,t0=(M^Y)&~K,t1=(M^Y)&K;
    if(affine(t0).reduce((F^(e?B:0))&t0))continue;
    if(!e && affine(M^Y).reduce(F&~Y))continue;
    Basis b1=affine(t1);
    for(int w=1;w<256;w++)for(int delta=0;delta<2;delta++){
     U W=X[w],m=W^(e?M:0),t2=Y&~m,t3=m&Y&(delta?K:~K),t4=m&Y&~t3;
     if(!delta && affine(t2).reduce(F&t2))continue;
     if(affine(t3).reduce((F^B)&t3))continue;
     ch++;
     Basis b2=affine(t2),b4=affine(t4);
     Basis GATE=affine(Y);
     U free1=Y&m&K;
     for(int l=0;l<7;l++)GATE.add(v[l]&free1);
     if(w!=128)for(int l=0;l<7;l++)GATE.add(v[l]&Y&W);
     for(auto [a,b,alpha,V]:G){
      if(e&&b1.reduce((F^V^B)&t1))continue;
      if(delta && b2.reduce((F^V)&t2))continue;
      if(b4.reduce((F^V^B)&t4))continue;
      hits++;
      U rhs=Y&(F^(m&((V&K)^B))^(delta?V:0));
      if(w!=128&&GATE.reduce(rhs))continue;
      uh++;
      Basis pre=affine(Y);if(w!=128)for(int l=0;l<7;l++)pre.add(v[l]&Y&W);
      for(int h=0;h<128;h++)if(h<(h^(k&127))){
       U Q=((V^X[h])&K)^B;
       if(e&&affine(M^Y).reduce((F^Q)&~Y))continue;
       U t=rhs^(free1&X[h]);
       if(w!=128&&pre.reduce(t))continue;
       tests++;
       if(w==128){
         bool ok=false;
         for(int z=1;z<128&&!ok;z++){
          Basis cur=pre;for(int l=0;l<7;l++)cur.add(v[l]&Y&X[z]);
          if(!cur.reduce(t))ok=true;
         }
         if(!ok)continue;
       }
       correct++;
       U zero=(delta?V:0)^(W&Q);
       if(proj(zero))continue;
       win++;
       if(win<10000)cout<<"candidate "<<e<<" "<<i<<" "<<k<<" "<<beta<<" "<<w<<" "<<delta<<" "<<a<<" "<<b<<" "<<alpha<<" "<<h<<endl;
      }
     }
    }
   }
  }
  cout<<"epsilon="<<e<<" selectors="<<ch<<" branches="<<hits<<" prefilter="<<uh<<" tested="<<tests<<" output="<<correct<<" phase="<<win<<endl;
  assert(correct==(e?48:15360)&&win==0);
 }
}
