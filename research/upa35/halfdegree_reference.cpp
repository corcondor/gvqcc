// Exact half-degree Bezout identity; mathematical reference, not a quantum map.
#define main upstream_main
#include "upstream/unified.cpp"
#undef main
pair<P,P> bezout(P r,P s){
 P a{1},b{},c{},d{1};
 while(!s.empty()){
  auto [q,t]=divmod(r,s);P aa=add(a,prod(q,c)),bb=add(b,prod(q,d));
  r=move(s);s=move(t);a=move(c);c=move(aa);b=move(d);d=move(bb);
 }
 assert(r.size()==1);int v=inv(r[0]);for(int&x:a)x=mul(x,v);for(int&x:b)x=mul(x,v);return {a,b};
}
P even_embed(const P&a){P b(a.empty()?0:2*a.size()-1);for(int j=0;j<(int)a.size();j++)b[2*j]=a[j];return b;}
int main(int argc,char**argv){
 init();assert(argc==2);ifstream f(argv[1],ios::binary);assert(f);U total;f.read((char*)&total,4);int count=0,maxdeg=0;
 for(U sample=0;sample<total;sample++){
  P s(70);for(int&x:s){U v;f.read((char*)&v,4);x=v;}f.seekg(70*4,ios::cur);assert(f);
  auto [p,want]=chart(s);int r=p.size()-1;if(!r){assert(want.empty());continue;}
  P u((r+2)/2),v((r+1)/2),n(r),xp(r+1);
  for(int j=0;j<=r;j++)(j%2?v:u)[j/2]=p[j];trim(u);trim(v);
  maxdeg=max(maxdeg,max(int(u.size()),int(v.size()))-1);
  auto [a,b]=bezout(u,v);assert(add(prod(a,u),prod(b,v))==P{1});
  P xinv(p.begin()+1,p.end()); // X^-1 mod P, since P(0)=1.
  P inverse=mod(add(even_embed(a),prod(xinv,even_embed(b))),p);
  for(int j=1;j<=r;j+=2)xp[j]=p[j];trim(xp);
  assert(mod(prod(xp,inverse),p)==P{1});
  for(int k=0;k<r;k++)for(int j=k+1;j<=r;j++)n[k]^=mul(p[j],s[j-k-1]);trim(n);
  assert(mod(prod(n,inverse),p)==want);count++;
 }
 assert(f.peek()==EOF);
 cout<<"{\"scope\":\"classical exact half-degree Bezout identity only; coherent quotient-ring inverse NOT implemented\",\"inputs\":"<<total
 <<",\"nonzero_cases\":"<<count<<",\"max_Bezout_input_degree\":"<<maxdeg
 <<",\"identity\":\"P=U(X^2)+X V(X^2), aU+bV=1 => (XP')^-1=a(X^2)+X^-1 b(X^2) mod P\",\"identity_errors\":0,\"A_errors\":0}\n";
}
