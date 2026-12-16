// General Boolean-lift GF(16) inverse; source basis determined from existing tower.
// Five-AND formula: https://slopdealer.com/research/papers/mf-168/
// Independently verified on all 16 subfield elements. The fifth product
// coordinate is retained through use of the inverse and removed by HMR.
struct Inv5Plan {
 array<int,4> x{}, inaff{}; array<int,5> out{};
 vector<pair<int,int>> steps;
 vector<array<int,3>> transform;
};
constexpr int ICONST=1<<9;
Inv5Plan inv5plan;
int eval5(int f,int v){return parity((f&511)&v)^bool(f&ICONST);}
void init5(){
 int theta=0;for(int i=1;i<16;i++){int a=applycols(subbasis,i);if((fpow(a,4)^a^1)==0){theta=a;break;}}assert(theta);
 vector<int> can{1,theta,mul(theta,theta),fpow(theta,3)};
 vector<int> can2tower(4), tower2can(4);
 for(int k=0;k<4;k++)can2tower[k]=applycols(toTower,can[k]);
 for(int i=0;i<4;i++){for(int j=0;j<16;j++)if(applycols(can2tower,j)==(1<<i))tower2can[i]=j;assert(tower2can[i]);}
 auto &p=inv5plan; for(int i=0;i<4;i++)for(int j=0;j<4;j++)if(tower2can[j]>>i&1)p.x[i]|=1<<j;
 int a=p.x[0],b=p.x[1],c=p.x[2],d=p.x[3],g1=16,g2=32,g3=64,g4=128,g5=256;
 p.steps={{ICONST^a,ICONST^b},{a^b^c,ICONST^d^g1},{ICONST^a^c^d,b^c^g1},{ICONST^c^d,ICONST^c^g3},{b^c^g2^g3,ICONST^a^d^g4}};
 array<int,4> y{ICONST^a^b^c^g5,a^c^g1^g2^g3,ICONST^b^c^d^g1^g4,ICONST^a^c^g2^g5};
 for(int i=0;i<4;i++){
  int r=0;for(int j=0;j<4;j++)if(can2tower[j]>>i&1)r^=y[j];
  p.inaff[i]=r&(ICONST|15);p.out[i]=(r>>4)&31;
 }
 set<int> S{0};for(int i=0;i<4;i++){auto old=S;for(int x:old)S.insert(x^p.out[i]);}assert(S.size()==16);
 for(int j=0;j<5;j++)if(!S.count(1<<j)){p.out[4]=1<<j;break;}assert(p.out[4]);
 auto rows=p.out;vector<array<int,3>> ops;
 for(int j=0;j<5;j++){int i=j;while(i<5&&!(rows[i]>>j&1))i++;assert(i<5);if(i!=j){swap(rows[i],rows[j]);ops.push_back({34,i,j});}for(i=0;i<5;i++)if(i!=j&&(rows[i]>>j&1)){rows[i]^=rows[j];ops.push_back({33,j,i});}}
 for(int i=0;i<5;i++)assert(rows[i]==1<<i);reverse(ops.begin(),ops.end());p.transform=ops;
 for(int v=0;v<16;v++){int t=v;for(int i=0;i<5;i++){auto [l,r]=p.steps[i];t|=(eval5(l,t)&eval5(r,t))<<(4+i);}int z=0;for(int i=0;i<4;i++)z|=(eval5(p.inaff[i],t)^parity(p.out[i]&(t>>4)))<<i;int a=applycols(subbasis,v);assert(z==(a?applycols(toTower,inv(a)):0));}
 cerr<<"five-AND GF16 chart verified, theta="<<theta<<"\n";
}
void lin5(Full&t,int f,int dst,int n,const array<int,5>&g){if(f&ICONST)t.x(dst);for(int j=0;j<4;j++)if(f>>j&1)t.cx(n+j,dst);for(int j=0;j<5;j++)if(f>>(4+j)&1)t.cx(g[j],dst);}
void inv16five(Full&t,int n,int ni,int w,int s,bool clear){
 array<int,5> g{ni,ni+1,ni+2,ni+3,w};auto&p=inv5plan;
 auto transform=[&](bool rev){if(!rev)for(auto v:p.transform)t.op(v[0],g[v[1]],g[v[2]]);else for(auto it=p.transform.rbegin();it!=p.transform.rend();it++)t.op((*it)[0],g[(*it)[1]],g[(*it)[2]]);};
 auto affine=[&](){for(int i=0;i<4;i++)lin5(t,p.inaff[i],ni+i,n,g);};
 if(clear){affine();transform(true);}
 for(int k=0;k<5;k++){int i=clear?4-k:k;auto[l,r]=p.steps[i];lin5(t,l,s,n,g);lin5(t,r,s+1,n,g);if(!clear)t.ccx(s,s+1,g[i]);else t.erase(s,s+1,g[i]);lin5(t,r,s+1,n,g);lin5(t,l,s,n,g);}
 if(!clear){transform(false);affine();}
}
