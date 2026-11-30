// Mathematical reference for finite Laurent continued fractions.
// The input-dependent schedule here is NOT used to generate a quantum tape.
#define main upstream_main
#include "upstream/unified.cpp"
#undef main

P reciprocal(const P&f){
 assert(!f.empty()&&f[0]);P g(f.size());g[0]=inv(f[0]);
 for(int n=1;n<(int)f.size();n++){
  int v=0;for(int j=1;j<=n;j++)v^=mul(f[j],g[n-j]);g[n]=mul(v,g[0]);
 }
 return g;
}
struct Block{int start,v;};
vector<Block> parse(const P&a){
 vector<Block>blocks;int k=0;
 while(k<70){int j=k;while(j<70&&!a[j])j++;if(j==70)break;
  int v=j-k+1;assert(2*v<=70-k);blocks.push_back({k,v});k+=2*v;
 }
 return blocks;
}
P forward(P a){
 int k=0;while(k<70){int j=k;while(j<70&&!a[j])j++;if(j==70)break;
  int v=j-k+1;assert(2*v<=70-k);P g=reciprocal(P(a.begin()+j,a.end()));
  copy(g.begin(),g.end(),a.begin()+j);k+=2*v;
 }
 return a;
}
P backward(P a){
 auto b=parse(a);reverse(b.begin(),b.end());
 for(auto z:b){int j=z.start+z.v-1;P f=reciprocal(P(a.begin()+j,a.end()));copy(f.begin(),f.end(),a.begin()+j);}
 return a;
}
pair<P,P> toPA(const P&a){
 auto b=parse(a);if(b.empty())return {{1},{}};
 P n{0},d{1};
 // S = 1/(q0 + 1/(q1 + ...)); all q's have positive degree.
 for(auto it=b.rbegin();it!=b.rend();it++){
  int j=it->start+it->v-1;P q(a.begin()+j,a.begin()+j+it->v+1);reverse(q.begin(),q.end());
  P nn=d,dd=add(prod(q,d),n);n=move(nn);d=move(dd);
 }
 assert(!d.empty()&&d[0]);int c=inv(d[0]);for(int&x:d)x=mul(x,c);for(int&x:n)x=mul(x,c);trim(n);
 int r=d.size()-1;assert(r<=35&&int(n.size())<=r);P xp(r+1);
 for(int j=1;j<=r;j+=2)xp[j]=d[j];trim(xp);
 return {d,mod(prod(n,inverse_mod(xp,d)),d)};
}
int main(int argc,char**argv){
 init();assert(argc==2);ifstream f(argv[1],ios::binary);assert(f);U total;f.read((char*)&total,4);
 int maxblocks=0,low=0,maxgap=0;map<int,int>degree_hist;
 for(U sample=0;sample<total;sample++){
  P s(70);for(int&v:s){U x;f.read((char*)&x,4);v=x;}f.seekg(70*4,ios::cur);assert(f);
  P a=forward(s);auto blocks=parse(a);assert(backward(a)==s);assert(toPA(a)==chart(s));
  int degree=0;for(auto b:blocks){degree+=b.v;maxgap=max(maxgap,b.v);if(b.v>1)low++;}
  assert(degree==int(chart(s).first.size())-1);degree_hist[degree]++;maxblocks=max(maxblocks,int(blocks.size()));
 }
 assert(f.peek()==EOF);
 cout<<"{\"scope\":\"classical finite Laurent-CF reference only; dynamic quantum scheduling NOT implemented\",\"syndrome_inputs\":"<<total
 <<",\"roundtrip_errors\":0,\"direct_PA_errors\":0,\"max_blocks\":"<<maxblocks<<",\"max_quotient_degree\":"<<maxgap
 <<",\"nonunit_degree_blocks\":"<<low<<",\"data_field_words\":70,\"degree_sum_bound\":35,\"history_stored_in_zero_prefixes\":true}\n";
}
