#include <cmath>
#include <cstdio>
#include <algorithm>
#include <cstdint>
using namespace std;
constexpr int N=3133452;
static double rd(double x,int f){return ldexp(floor(ldexp(x,f)+.5),-f);}
struct V{double a[4];int f;};
static V T[2][2][32];
struct Config{int hi,k,mode;double max=0,minmargin=1;int bad=0,x=0,limit=0;};
int main(){
 for(int hi=0;hi<2;hi++)for(int p=0;p<2;p++)for(int j=0;j<32;j++){
  V &v=T[hi][p][j];double c=1+(2*j+1)/64.,f=1/sqrt((1<<p)*c),r=1/(64*c),h=35./128;
  int wlo[]={27,21,15,10},whi[]={31,25,19,14},*w=hi?whi:wlo;
  v.a[0]=rd(f*(1-h*r*r*r*r/8),w[0]);
  v.a[1]=rd(-f/(2*c),w[1]);
  v.a[2]=rd(f*(3./8+h*r*r)/(c*c),w[2]);
  v.a[3]=rd(-5*f/(16*c*c*c),w[3]);
  double vbound=v.a[2]+abs(v.a[3])/64+ldexp(1.,-(hi?20:17));
  v.f=(ldexp(vbound/64,19)<2046.5) ? 19:18;
 }
 Config cs[]={{0,0,0},{1,0,0},{1,7,0},{1,8,0},{1,9,0},{1,10,0},{1,8,1},{1,9,1},{1,10,1},{0,8,0},{1,10,2},{1,9,2},{1,9,3},{1,10,3},{1,11,3},{1,12,3},{1,13,3}};
 for(int x=1;x<=N;x++){
  int e=31-__builtin_clz((unsigned)x),p=e&1,k=e/2,m=x<<(21-e),b=m&65535,seg=(m>>16)&31,d=b-32768;
  double d7=ldexp((b&~511)+256-32768.,-21),d13=ldexp((b&~7)+4-32768.,-21), d15=ldexp((b&~1)+1-32768.,-21);
  double z=(1<<k)/sqrt((double)x),tol=ldexp(z,-24);
  for(auto &c:cs){
   auto &v=T[c.hi][p][seg];int f=v.f;
   int w=(int)floor(ldexp((c.mode>=2?d15:d13)*rd(v.a[2]+d7*v.a[3],c.hi?19:16),f)+.5);
   c.limit=max(c.limit,abs(w));
   int K=c.k-((c.mode==1&&f==18)?1:0),omit=0,bound=0;
   for(int i=0;i<K;i++){
    int mask=(1<<(K-i))-1;
    if((d>>i)&1)omit+=(w&mask)<<i;
    bound+=mask<<i;
   }
   double adjust=-omit+0.5*bound;
   if(c.mode==3){
    adjust=0;
    for(int i=0;i<16;i++)for(int j=0;j<12&&i+j<K;j++){
      int a=(d>>i)&1,b=(w>>j)&1;
      double W=ldexp(((i==15)^(j==11))?-1.:1.,i+j);
      adjust+=W*(.5*(a+b)-.25-a*b);
    }
   }
   double phi=v.a[0]+ldexp(d*v.a[1],-21)+ldexp(d*w+adjust,-21-f);
   double err=abs(phi-z),r=err/tol;
   if(r>c.max){c.max=r;c.x=x;}c.bad+=(r>1);c.minmargin=min(c.minmargin,ldexp(tol-err,-k));
  }
 }
 for(auto c:cs)printf("hi=%d K=%d mode=%d ratio=%.10f bad=%d absdelta=%d margin=%.17g x=%d\n",c.hi,c.k,c.mode,c.max,c.bad,c.limit,c.minmargin,c.x);
 for(int hi=0;hi<2;hi++){printf("hi=%d ftable ",hi);for(int p=0;p<2;p++){for(int j=0;j<32;j++)printf("%d,",T[hi][p][j].f);}puts("");}
}
