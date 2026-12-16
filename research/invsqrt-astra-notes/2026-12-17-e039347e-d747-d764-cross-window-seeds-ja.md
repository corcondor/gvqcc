# D747–764　測定前の種を選び直す：二次符号・先払い方向の候補検査

2026-12-17 JST。[親D553](https://github.com/corcondor/gvqcc/commit/b217c5a57d24f1f1bc5c47665d91b591e479ce0d) SHA-256 `e039347e769dfa4c62363bdcce1056e31cf54bc0c599e8f4a7d79dedf48c81cb`。36Q・33一般角・期待6T。**今回の実採用差0、期待実行 1,391.34375 paid、費用 58,632.643456 のまま。** 新KMB・再認定・提出なし。下界は指定した座標、固定測定履歴のブール計算に限る。

## 境界と既出との差

[前報D739–746](https://github.com/corcondor/gvqcc/commit/dd33356f2480c35208055d58c49357a196de1cc5) と同じ到達95点。宣言込みKMX・1始まり・命令直前の値。L21587の (a,b,c,e,h,r,g)=(q16,q34,q21,q18,q1,q27,q9)。+はXOR。

```
L21590 A=(e+r)(h+c+b)                       q15
L21600 B=(r+h)(1+h+g+A+a+e)                 q14
L21614 C=(c+B+A+r)(1+g+B+A+a)               q30
L21707 D=(h+g+B+r+C)(g+a+e+c+r)             q7
L21741 E=(B+A+e+c)(h+A+r+b)                 q7
L21773 K=(e+c+r)(h+a+c+b)                   q15
L21945 HMR q9 b1180                         g を消す
L21946 F=q7=A+K, O=q14=D+E+b+e+B+F
L21958 SWAP q7 q30
L21964 U=(b+c)(h+e+r+b)                     q7 if b1180
L21975 w=q5*q7                              q9 if b1180
L21987 j=q18*q9                             q15 if b1180
L22018 CCZ q21 q1 q27                       if b1180
L22120 HMR q30                              F返却
```

値を読む時刻と、返せる時刻を分ける着想は [ATG §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6108-L6145)。実際の判定は [Soeken §II (3)–(4)](https://arxiv.org/pdf/2005.01778) の二入力積＋線形形式、[KickMix §II.1 (1)](https://arxiv.org/html/2610.23832v2#S2.SS1)のHMR符号。幾何価格はpaidと置かない。[D222](https://github.com/corcondor/gvqcc/blob/84ffc67ae9b00e22744dcf8a477ea0c6a75d205a/research/invsqrt-astra-notes/2026-12-16-f645cb0c-d222-d224-temporal-factor-ja.md)のようにF,O,Uをすべて出口に要求せず、F自体を変更または分岐で後払いする。

## 1　D747–752　後払いまたは前払い

- Fは二つの積の和。独立した二次形式の二平面への分解から第一積の20候補を選び、測定前にはそれとOのみを5積で作り、b1180=1でのみ残り一積を払う案。発火前比で1積、追加の発火時1積なら見込み差は平均0.5。Fの別用途b474や消去・符号を無視しても、第一積を固定し、第二積を片側でアフィン化する前報の面判定で20×10,795組から22組、第三積955,570組＋厳密二積判定で残り0。CPU 42.655+3.754秒。
- 別案はUを先に作り、合計3積までにU,Fを揃えてからOに3積。面上でFを無償追加して選んだ第二積4,455平面のうち、第三積でFを完成できる異なる拡張空間11。すべてOの3積化に失敗。Fの完成が遅い形の否定ではない。

## 2　D753–759　Fに代える種tを補正側から決定

b1180だけを1とする生履歴。L21945の (a,b,c,e,h,r,O,q35,q23) と L21964のq5を固定して465状態。Pは定数・この10方向・U,w,jの線形包。H=q21·q27@L22018。CCZの中間因子だけを変える緩和で、目的符号を Q₂(P)+H·P+D で割る。Dは追加の遅延符号。tを(a,b,c,e,h,r,O)の21個の非対角二次単項式のXORとし、各 L∈P+span(H) に対して [t L]=[目的] を連立一次で解く。定数成分は既にQ₂に含む。即時の目的をL22018–22073で実際に払う符号、D=0とすると t は 4182=F と11158=F+Uだけ。目的をgとしDに以前の93列を与えた緩和では32個。後者は選別用で、この93列が全ての時刻を網羅するという主張はしない。採用しなかった候補を下のコードに整数で固定したので、その生成辞書がなくても下界の部分は再現可能。

前報のFをtで置換し、O,tが指定7変数から5積以内で同時生成できるかを検査。F以外の31個→第一積82平面→第二積延べ885,190通りで0。tを無償追加するのは、当該面上で非アフィンなら初めてtが線形包に加わる1積を消せるため。tを第2積までに完成可能な場合は別扱いして3積の余裕を残す。CPU 74.470秒。

またgの代替補正に後の4積まで借りる緩和も調べた。三因子の積が残れば、その3次元平面の全7非零法線 ℓ は g∈Q₂(V)+ℓQ₂(V) を満たす必要がある。上の基本10方向とF,U,w、下記p,q、v+w'を同時に与えても、465代表点で法線は31本。すべてa成分が1なので異なる二本のXORすら集合に残らない。時間無視の一CCZ緩和に限る。

## 3　D760–764　後段そのものを短縮できるか

[D199–201](https://github.com/corcondor/gvqcc/commit/14595ef208e608ea5d0d9f02386cc66560c7bf20)の末尾2積の差し替えと違い、前2積も自由化してq9の新しい出口Jだけを要求した。

```
L22334 p=h(1+O+b+e)
L22374 q=(1+O+b+e+c)(p+e+h)
L22434 v=(r+b+e+h+O+p+q)(1+b+c+e+h+O+q)
L22499 w'=(O+b)(p+b+c+e)
L22623 J=q9=1+b+c+O+p+q+v+w'
```

(b,c,e,h,r,O)の47点とaを含む79点ではJは4次だが3積の解は0。さらにL21587の95点に引き戻し、aも許して、(g,A,B,C,D,E)の63非零XOR（Kは既に従属）またはUを1方向だけ無償で持ち越しても、計690,880第一積に対して残り2積でJを作れる例は0。実配線でこれらの種を保持できたとの主張ではない。CPU 2.295秒。したがって次は **Jの積数を4から変えず、最終の測定位相自体を変える**。

## 付録：主要二判定の再現コード

Linux、g++ -O3 -std=c++17。乱数なし。第一コードをstrict_d754.cppとしてコンパイル・実行。第二検査は第一コードの`U T;`以降を二つ目のコードブロックに置換し、W[4096]をW[2048]にする。Uの各bitは(a,b,c,e,h,r,g)を下位から詰めた到達点で、未到達を0にしてある。tマスクは(a,b,c,e,h,r,O)の辞書式の二変数組。検査に使った元ファイルSHA-256はそれぞれ `f25a98a1e9291071d14bc07edb14438faa1da83f19ba92c74399479cda7942ca`、`b3154efc776544d8831ddcabf2521522880d7326a7a20ddcfacfa0769704a58d`。

```cpp
#include<bits/stdc++.h>
using namespace std;
using L=uint64_t;using U=__uint128_t;
struct Hs{size_t operator()(U z) const{return (z^(z>>64))*0xe9b5973af925dacbULL;}};
U F=(U(0x60c2803a8a202a90ULL)<<64)|0x000a100aca603a90ULL;
U O=(U(0xf003c07838386398ULL)<<64)|0x1f00780e0e0e38ccULL;
U M=(U(0xf1e3ce7bbbbb6ffeULL)<<64)|0x1f3e7bceeeeffeffULL;
inline int msb(U a){return (a>>64)?127-__builtin_clzll(a>>64):63-__builtin_clzll(a);}
struct B{
 U z[128];int p[128],n;U valid;
 B():n(0),valid(0){}
 U rem(U v){while(v&valid){int i=msb(v&valid);v^=z[i];}return v;}
 bool has(U v){while(v){int i=msb(v);if(!(valid>>i&1))return false;v^=z[i];}return true;}
 bool add(U v){v=rem(v);if(!v)return false;int i=msb(v);valid|=U(1)<<i;p[n++]=i;z[i]=v;return true;}
};
U W[4096];long long stat[12];
void insert(int j,U v){int k=1<<j;for(int i=0;i<k;i++)W[i+k]=W[i]^v;}

bool oneprod(U m,U o,int n){
 B q;
 for(int i=0;i<n;i++)q.add(W[1<<i]&m);
 if(q.has(o&m))return true;
 for(int i=2;i<(1<<n);i+=2){
  B r;
  for(int k=0;k<n;k++){r.add(W[1<<k]&m);r.add(W[1<<k]&m&W[i]);}
  if(r.has(o&m))return true;
 }
 return false;
}
bool twoprods(U m,U o,int n){
 B q;
 for(int i=0;i<n;i++)for(int j=0;j<=i;j++)q.add(W[1<<i]&W[1<<j]&m);
 bool fq=q.has(o&m);if(fq){
  stat[3]++;
  for(int a=2;a<(1<<n);a+=2)for(int b=a+2;b<(1<<n);b+=2)if((a^b)>b){
   B r;for(int k=0;k<n;k++){U v=W[1<<k]&m;r.add(v);r.add(v&W[a]);r.add(v&W[b]);}
   if(r.has(o&m))return true;
  }
 }
 B lin;
 int label[128]={},ker[4096]={},sz=1;
 for(int k=0;k<n;k++){
  U v=q.rem(o&W[1<<k]&m);int lab=1<<k;
  while(v&lin.valid){int j=msb(v&lin.valid);v^=lin.z[j];lab^=label[j];}
  if(!v){for(int j=0;j<sz;j++)ker[j+sz]=ker[j]^lab;sz*=2;}
  else{int j=msb(v);lin.valid|=U(1)<<j;lin.z[j]=v;label[j]=lab;}
 }
 if(sz>1)stat[6]++;
 for(int e=1;e<sz;e++){
  int i=ker[e]^1;if(i<=1)continue;
  U u=W[i]&m;B r;
  for(int k=0;k<n;k++)r.add(W[1<<k]&(m^u));
  if(!r.has(o&(m^u)))continue;
  stat[4]++;
  B a; for(int k=0;k<n;k++)for(int j=0;j<=k;j++)a.add(W[1<<k]&W[1<<j]&u);
  if(!a.has(o&u))continue;
  stat[5]++;
  if(oneprod(u,o,n))return true;
 }
 return false;
}


U I[128];
bool three(U m,U o,int n){
 int k=0;B r;
 for(int j=0;j<n;j++)if(r.add(I[j]&m))insert(k++,I[j]&m);
 if(twoprods(m,o,k))return true;
 for(int a=2;a<(1<<k);a+=2)for(int b=a+2;b<(1<<k);b+=2)if((a^b)>b){
  stat[0]++;
  insert(k,W[a]&W[b]);
  if(twoprods(m,o,k+1))return true;
 }
 return false;
}


U T;
bool grant(U m){
 B r;
 for(int j=0;j<8;j++)r.add(I[j]&m);
 if(r.has(T&m))return true;
 return three(m,O,9);
}
int main(){
 I[0]=M;
 for(int j=0;j<7;j++){U v=0;for(int k=0;k<128;k++)if(k>>j&1)v|=U(1)<<k;I[j+1]=v&M;}
 for(int i=0;i<8;i++)insert(i,I[i]);
 U Z[256];copy(W,W+256,Z);
 for(int t:{11158,7147,8235,103404,104529,107409,108588,153452,154833,157457,158892,251094,253803,255147,257814,1578833,1580268,1582892,1584273,1676523,1679190,1680534,1683243,1724523,1727446,1728534,1731499,1823697,1824876,1827756,1828881}){
  int bit=0;T=0;
  for(int i=1;i<=7;i++)for(int j=i+1;j<=7;j++,bit++)if(t>>bit&1)T^=I[i]&(j==7?O:I[j]);
  I[8]=T;
  bool good[256]={};
  int dirs=0,planes=0,early=0,ok=0;
  for(int i=2;i<256;i+=2){good[i]=grant(Z[i])&&grant(Z[i+1]);dirs+=good[i];}
  for(int i=2;i<256;i+=2)if(good[i])for(int j=i+2;j<256;j+=2)if(good[j]&&(i^j)>j&&good[i^j]){
   planes++;I[9]=Z[i]&Z[j];
   for(int k=0;k<8;k++)insert(k,I[k]);insert(8,I[9]);insert(9,T);
   B lin;for(int k=0;k<9;k++)lin.add(W[1<<k]);assert(!lin.has(T));
   bool lazy=false;
   for(int a=2;a<512;a+=2)for(int b=a+2;b<512;b+=2)if((a^b)>b){
    U z=W[a]&W[b];insert(10,z);
    if(lin.has(T^z)){lazy=true;continue;}
    if(twoprods(M,O,11)){if(ok<20)printf("head %d %d %d %d %d\n",t,i,j,a,b);ok++;}
   }
   if(lazy){early++;if(three(M,O,10)){printf("early %d %d %d\n",t,i,j);ok++;}}
  }
  printf("mask %d dirs %d planes %d early %d hits %d sec %.3f\n",t,dirs,planes,early,ok,double(clock())/CLOCKS_PER_SEC);fflush(stdout);
 }
}
```

```cpp
U VV[]={(U(0xf1e3ce7bbbbb6ffeULL)<<64)|0x1f3e7bceeeeffeffULL,(U(0xa0a28a2aaaaa2aaaULL)<<64)|0x0a2a2a8aaaaaaaaaULL,(U(0xc0c0cc4888884cccULL)<<64)|0x0c0c48ccccccccccULL,(U(0xf0e0c070b0b060f0ULL)<<64)|0x103070c0e0e0f0f0ULL,(U(0xf100ce00bb006f00ULL)<<64)|0x1f007b00ee00fe00ULL,(U(0xf1e30000bbbb0000ULL)<<64)|0x1f3e0000eeef0000ULL,(U(0xf1e3ce7b00000000ULL)<<64)|0x1f3e7bce00000000ULL,(U(0xf003c07838386398ULL)<<64)|0x1f00780e0e0e38ccULL,(U(0xf1e3ce7bbbbb6ffeULL)<<64)|0x0000000000000000ULL,(U(0x00c3003883002c00ULL)<<64)|0x0002000cc2003c00ULL,(U(0x0000441229110000ULL)<<64)|0x00002a4886aa0000ULL,(U(0x00404a0000a104a0ULL)<<64)|0x05042100004a4850ULL,(U(0xa102041208a04a04ULL)<<64)|0x00045084200a0050ULL,(U(0x0003020aa02120c0ULL)<<64)|0x0c022104400230c0ULL,(U(0x6001800209200690ULL)<<64)|0x0008100608600690ULL,(U(0x0003ce003b806c1eULL)<<64)|0x00007bc00ee03e0fULL,(U(0x30000c300830200cULL)<<64)|0x100c08000c20300cULL}; 
int main(){
 int n=8; for(int k=0;k<n;k++)I[k]=VV[k];
 assert(I[0]==M);
 for(int i=1;i<=64;i++){U seed=0;if(i==64)seed=VV[16];else for(int j=0;j<6;j++)if(i>>j&1)seed^=VV[j+8]; I[8]=seed;
 bool hit=three(M,VV[15],9); 
 if(hit)cout<<"seed "<<i<<" yes"<<endl;
 }
 cout<<"tested "<<stat[0]<<" cpu "<<double(clock())/CLOCKS_PER_SEC<<endl;
}

```
