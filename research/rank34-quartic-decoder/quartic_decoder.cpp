// General unknown-support rank34->35 completion. Independent CPU reference, NOT KMB.
// GF(2^12), primitive element 2, modulus 0x1053. s[k] = sum v*x^(k+1).
#include <bits/stdc++.h>
using namespace std;
using P=vector<int>;
int ex[8190],lg[4096];
int mul(int a,int b){return a&&b?ex[lg[a]+lg[b]]:0;}
int inv(int a){if(!a)throw runtime_error("zero inverse");return ex[4095-lg[a]];}
int divf(int a,int b){return mul(a,inv(b));}
void init(){int x=1;for(int i=0;i<4095;i++){ex[i]=ex[i+4095]=x;lg[x]=i;x<<=1;if(x&4096)x^=0x1053;}assert(x==1);}
void trim(P& p){while(!p.empty()&&!p.back())p.pop_back();}
int ev(const P&p,int x){int r=0;for(auto i=p.rbegin();i!=p.rend();++i)r=mul(r,x)^*i;return r;}
P conv(const P&a,const P&b){if(a.empty()||b.empty())return{};P c(a.size()+b.size()-1);for(size_t i=0;i<a.size();i++)for(size_t j=0;j<b.size();j++)c[i+j]^=mul(a[i],b[j]);trim(c);return c;}
void axpy(P& a,const P& b,int v,int shift=0){if(!v)return;a.resize(max(a.size(),b.size()+shift));for(size_t i=0;i<b.size();i++)a[i+shift]^=mul(v,b[i]);trim(a);}

int deg(const P&p){return (int)p.size()-1;}
pair<P,P> qr(P a,const P& b){
 if(b.empty())throw runtime_error("zero divisor");
 P q(max(0,deg(a)-deg(b)+1));int ib=inv(b.back());
 while(!a.empty()&&deg(a)>=deg(b)){int j=deg(a)-deg(b),c=mul(a.back(),ib);q[j]^=c;axpy(a,b,c,j);}
 trim(q);return{q,a};
}
P mod(P a,const P&b){return qr(move(a),b).second;}
P productmod(const P&a,const P&b,const P&q){return mod(conv(a,b),q);}
P inversemod(const P&a,const P&q){
 if(a.empty())throw runtime_error("zero residue");
 P x=q,y=a,u{},v{1};
 while(!y.empty()){auto [h,r]=qr(x,y);P w=u;axpy(w,conv(h,v),1);x=move(y);y=move(r);u=move(v);v=move(w);}
 if(x.size()!=1)throw runtime_error("nonunit");
 int f=inv(x[0]);for(int&z:u)z=mul(z,f);return mod(u,q);
}
P gcdp(P a,P b){while(!b.empty()){P r=mod(a,b);a=move(b);b=move(r);}return a;}
bool irreducible4(const P&q){
 P x{0,1},r=x;
 for(int i=0;i<48;i++){r=productmod(r,r,q);if(i==23){P g=r;axpy(g,x,1);if(gcdp(q,g).size()!=1)return false;}}
 return r==x;
}
using Row=array<P,2>;
pair<int,int> lead(const Row&c){return max(make_pair(deg(c[0])+1,0),make_pair(deg(c[1]),1));}
void reduce_rows(array<Row,2>&c){
 while(lead(c[0]).second==lead(c[1]).second){
  auto a=lead(c[0]),b=lead(c[1]);int i=a.first<b.first?1:0,j=1-i,k=lead(c[i]).second;
  int shift=deg(c[i][k])-deg(c[j][k]);int f=divf(c[i][k].back(),c[j][k].back());
  for(int l=0;l<2;l++)axpy(c[i][l],c[j][l],f,shift);
 }
}
int co(const P&p,int i){return i>=0&&i<(int)p.size()?p[i]:0;}
optional<P> solve(vector<P> a,int n){
 vector<int> piv;int r=0;
 for(int j=0;j<n;j++){
  int k=r;while(k<(int)a.size()&&!a[k][j])k++;
  if(k==(int)a.size())continue;swap(a[r],a[k]);int f=inv(a[r][j]);for(int&x:a[r])x=mul(x,f);
  for(int k2=0;k2<(int)a.size();k2++)if(k2!=r&&a[k2][j]){f=a[k2][j];for(int c=0;c<=n;c++)a[k2][c]^=mul(f,a[r][c]);}
  piv.push_back(j);r++;
 }
 for(int i=r;i<(int)a.size();i++)if(a[i][n])return nullopt;
 P v(n);for(int i=0;i<r;i++)v[piv[i]]=a[i][n];return v;
}
vector<P> qs;P U{1};long swaps=0,cases=0,errors=0,deg35=0,degree_skew=0;
ofstream fixture;
void init_moduli(){
 mt19937 g(2026120917);
 while(qs.size()<17){P q{1+(int)(g()%4095),(int)(g()%4096),(int)(g()%4096),(int)(g()%4096),1};
  if(find(qs.begin(),qs.end(),q)!=qs.end()||!irreducible4(q))continue;qs.push_back(q);U=conv(U,q);}
 assert(U.size()==69);
}
P syndrome(const vector<pair<int,int>>&e){
 P s(70);for(auto [p,v]:e){int x=ex[p],c=mul(v,x);for(int&z:s){z^=c;c=mul(c,x);}}return s;
}
Row decode(const P&s,bool capture){
 P g(68);for(int j=0;j<68;j++)for(int k=1;k<=68-j;k++)g[j]^=mul(U[j+k],s[k-1]);trim(g);
 int f1=0,f2=0;for(int k=0;k<=68;k++){f1^=mul(U[k],s[k]);f2^=mul(U[k],s[k+1]);}
 array<Row,2> cols={Row{P{1},P{}},Row{P{},P{1}}};
 array<P,2> r={P{1},g};
 vector<P> heads;P flags;
 for(const P&q:qs){
  P u=mod(r[0],q),v=mod(r[1],q);int hswap=v.empty();if(hswap){swap(u,v);swap(cols[0],cols[1]);swap(r[0],r[1]);++swaps;}
  if(v.empty())throw runtime_error("both residuals zero");
  P h=productmod(u,inversemod(v,q),q);
  heads.push_back(h);flags.push_back(hswap);
  Row next0,next1;
  for(int j=0;j<2;j++){next0[j]=conv(q,cols[1][j]);next1[j]=cols[0][j];axpy(next1[j],conv(h,cols[1][j]),1);}
  P z=r[0];axpy(z,conv(h,r[1]),1);auto [nr,rem]=qr(z,q);if(!rem.empty())throw runtime_error("CRT remainder");
  r={r[1],nr};cols={next0,next1};
 }
 reduce_rows(cols);auto d0=lead(cols[0]),d1=lead(cols[1]);
 if(d0.first+d1.first!=69)throw runtime_error("degree determinant");
 if(min(d0.first,d1.first)!=34)degree_skew++;
 for(int t=max(0,min(d0.first,d1.first));t<=35;t++){
  vector<pair<int,int>> shifts;
  for(int i=0;i<2;i++)for(int k=0;k+lead(cols[i]).first<=t;k++)shifts.emplace_back(i,k);
  int n=shifts.size();vector<P> mat(3,P(n+1));mat[2][n]=1;
  for(int j=0;j<n;j++){auto [i,k]=shifts[j];const auto &a=cols[i][0],&b=cols[i][1];
   mat[0][j]=co(a,t-1-k)^mul(f1,co(b,t-k));
   mat[1][j]=co(a,t-2-k)^mul(f1,co(b,t-1-k))^mul(f2,co(b,t-k));
   mat[2][j]=co(b,t-k);
  }
  auto v=solve(mat,n);if(!v)continue;Row out;
  for(int j=0;j<n;j++){auto [i,k]=shifts[j];for(int h=0;h<2;h++)axpy(out[h],cols[i][h],(*v)[j],k);}
  if(deg(out[1])!=t||out[1].back()!=1||deg(out[0])>=t)throw runtime_error("terminal degree");
  P chk=out[0];axpy(chk,conv(g,out[1]),1);if(!mod(chk,U).empty())throw runtime_error("terminal congruence");
  if(t==35)++deg35;
  if(capture&&fixture){array<uint16_t,68> row{};for(int i=0;i<17;i++)for(int k=0;k<4;k++)row[4*i+k]=co(heads[i],k);fixture.write((char*)row.data(),sizeof(row));}
  return out;
 }
 throw runtime_error("no terminal solution");
}
vector<pair<int,int>> recover(const Row&z,const P&uvalues){
 const P &n=z[0],&d=z[1];P derivative(max(0,deg(d)));for(int i=1;i<(int)d.size();i+=2)derivative[i-1]=d[i];
 vector<pair<int,int>> e;
 for(int p=0;p<4095;p++){int x=ex[p];if(ev(d,x))continue;int a=mul(x,mul(uvalues[p],ev(derivative,x)));int v=divf(ev(n,x),a);if(!v)throw runtime_error("zero root amplitude");e.emplace_back(p,v);}
 if((int)e.size()!=deg(d))throw runtime_error("not split");return e;
}
P uv(4095);
void check(const P&s,const P&m,int expected,int w,bool capture){
 ++cases;try{auto z=decode(s,capture);auto e=recover(z,uv);int ph=0;for(auto[p,v]:e)ph^=__builtin_parity(v&m[p]);if(syndrome(e)!=s||ph!=expected||(w>=0&&w!=(int)e.size()))++errors;}catch(exception&e){if(errors<8)cerr<<"case "<<cases<<": "<<e.what()<<endl;++errors;}
}
void report(const string&name){cout<<"{\"group\":\""<<name<<"\",\"cases\":"<<cases<<",\"errors\":"<<errors<<",\"degree35\":"<<deg35<<",\"degree_skew\":"<<degree_skew<<",\"projective_swaps\":"<<swaps<<"}"<<endl;cases=errors=deg35=degree_skew=swaps=0;}
int main(int argc,char**argv){
 if(argc!=4)return 2;init();init_moduli();fixture.open(argv[2],ios::binary);
 ofstream qout(argv[3]);for(auto &q:qs){for(auto x:q)qout<<x<<" ";qout<<"\n";}
 for(int i=0;i<4095;i++){uv[i]=ev(U,ex[i]);assert(uv[i]);}
 ifstream f(argv[1],ios::binary);array<uint16_t,4167>row;int i=0;
 while(f.read((char*)row.data(),sizeof(row))){P s(row.begin(),row.begin()+70),m(row.begin()+70,row.begin()+4165);check(s,m,row[4165],row[4166]==65535?-1:row[4166],true);++i;
 if(i==2304)report("PR674-balanced");if(i==2305)report("PR674-shot7443");if(i==2561)report("f8108-primary");if(i==2817)report("f8108-holdout");}
 if(i!=2817||f.gcount())return 3;
 mt19937 g(2026120918);
 for(int w=0;w<=35;w++)for(int j=0;j<64;j++){
  set<int> p;while((int)p.size()<w)p.insert(g()%4095);vector<pair<int,int>>e;P m(4095);for(int&x:m)x=g()%4096;int ph=0;
  for(int x:p){int v=1+g()%4095;e.emplace_back(x,v);ph^=__builtin_parity(v&m[x]);}
  check(syndrome(e),m,ph,w,false);
 }

 report("fresh-balanced");
 // Construct high-weight cases where the entire first quartic residue
 // vanishes. No support is supplied to the decoder, only S and mask.
 auto constraints=[&](int pos,int kind)->P{
  P unit=syndrome({{pos,1}});
  if(kind==1){
   P out(2);
   for(int k=0;k<=68;k++){out[0]^=mul(U[k],unit[k]);out[1]^=mul(U[k],unit[k+1]);}
   return out;
  }
  P gg(68);
  for(int j=0;j<68;j++)for(int k=1;k<=68-j;k++)gg[j]^=mul(U[j+k],unit[k-1]);
  trim(gg);auto rr=mod(gg,qs[0]);rr.resize(4);return rr;
 };
 for(int kind=0;kind<2;kind++){
  int n=kind?2:4;
  for(int trial=0;trial<256;){
   set<int> pos;while((int)pos.size()<35)pos.insert(g()%4095);
   vector<pair<int,int>> e;vector<P> mat(n,P(n+1));
   int i=0;
   for(int p:pos){
    P c=constraints(p,kind);
    if(i<35-n){
     int v=1+g()%4095;e.emplace_back(p,v);
     for(int k=0;k<n;k++)mat[k][n]^=mul(c[k],v);
    }else{
     e.emplace_back(p,0);for(int k=0;k<n;k++)mat[k][i-(35-n)]=c[k];
    }
    ++i;
   }
   auto vals=solve(mat,n);if(!vals||any_of(vals->begin(),vals->end(),[](int v){return v==0;}))continue;
   for(int j=0;j<n;j++)e[35-n+j].second=(*vals)[j];
   P m(4095);for(int&v:m)v=g()%4096;int ph=0;for(auto[p,v]:e)ph^=__builtin_parity(v&m[p]);
   P s=syndrome(e);
   if(kind==0){
    P gg(68);for(int j=0;j<68;j++)for(int k=1;k<=68-j;k++)gg[j]^=mul(U[j+k],s[k-1]);trim(gg);
    if(!mod(gg,qs[0]).empty())throw runtime_error("force residue failed");
   }else{
    int f1=0,f2=0;for(int k=0;k<=68;k++){f1^=mul(U[k],s[k]);f2^=mul(U[k],s[k+1]);}if(f1||f2)throw runtime_error("force boundary failed");
   }
   check(s,m,ph,35,false);trial++;
  }
  report(kind?"w35-both-boundary-zero":"w35-first-quartic-residue-zero");
 }
}

