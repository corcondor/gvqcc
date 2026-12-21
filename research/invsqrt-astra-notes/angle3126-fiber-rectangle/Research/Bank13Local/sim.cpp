#include <bits/stdc++.h>
using namespace std;
using W=uint64_t;using U=__uint128_t;using X=uint32_t;
int bit(U t){return W(t)?__builtin_ctzll(W(t)):64+__builtin_ctzll(W(t>>64));}
int cnt(U t){return __builtin_popcountll(W(t))+__builtin_popcountll(W(t>>64));}
X P[77]; U MA,MB,F=(U(1)<<77)-1,C=(U(1)<<76)-1;
U readu(){W l,h;cin>>l>>h;return l|(U(h)<<64);}
struct Fix{X B[22]{};U T[22]{},D[64]{};int d=0;
 bool add(X v,U &h,bool fill){
 while(v){int i=__builtin_ctz(v);if(!B[i]){if(fill)B[i]=v,T[i]=h;return false;}v^=B[i];h^=T[i];}return true;
 }
 bool span(U free,U &target){
  for(U w=free;w;w&=w-1){int i=bit(w);U h=U(1)<<i;if(add(P[i],h,true))D[d++]=h;}
  X v=0;for(U w=target;w;w&=w-1)v^=P[bit(w)];return add(v,target,false);
 }
};
int main(int argc,char**argv){
 MA=readu();MB=readu();for(int i=0;i<77;i++)cin>>P[i];
 int amax=atoi(argv[1]),total=atoi(argv[2]);U a=MA;
 Fix sa;if(!sa.span(F^MA,a))return 0;
 int best=999;int ns=0,nm=0;long long count=0;
 for(W i=0;i<(W(1)<<sa.d);i++){
  if(i)a^=sa.D[__builtin_ctzll(i)];int wc=cnt(a&C);if(wc>amax)continue;ns++;
  U w=MB&a,v=MB&~a;Fix sw,sv;if(!sw.span(a&~MB,w)||!sv.span(F&~(a|MB),v))continue;
  int mn=999;U G[60][4096];int N[60]{};int wmax=total-wc-cnt(v&MB);
  for(W j=0;j<(W(1)<<sw.d);j++){
    if(j)w^=sw.D[__builtin_ctzll(j)];if(!w||w==a)continue;int z=cnt(w&C);if(z<=wmax&&N[z]<4096)G[z][N[z]++]=w,mn=min(mn,z);
  }
  if(mn==999)continue;nm++;int vmax=total-wc-mn;
  for(W j=0;j<(W(1)<<sv.d);j++){
    if(j)v^=sv.D[__builtin_ctzll(j)];int z=cnt(v&C);if(!v||z>vmax)continue;
    for(int t=mn;t<=total-wc-z;t++)for(int r=0;r<N[t];r++){
      U b=v^G[t][r];best=min(best,t+z+wc);count++;
      cout<<W(a)<<" "<<W(a>>64)<<" "<<W(b)<<" "<<W(b>>64)<<"\n";
    }
  }
 }
 cerr<<"scanned "<<ns<<" "<<nm<<" emitted "<<count<<" minimum "<<best<<" time "<<clock()/1.e6<<endl;
}
