// Scalar formulas use only 127x127 edge tables. No allocation scales like n^3.
#include <algorithm>
#include <cmath>
#include <limits>
constexpr int n=127, nn=n*n, tables=20;
using Mat=double[nn];
using Row=Mat[tables];
inline double cross(const Row& a,const Row& b,int ij,int jk,int ik) {
    double e=a[0][ij],h=a[1][ij],r=b[0][jk],s=b[1][jk];
    double fa=e*a[4][ij]+h*a[5][ij];
    double fb=r*a[6][ij]+s*a[7][ik];
    double ff=e*(r*a[8][ij]+s*a[9][ik])+h*(r*a[10][ij]+s*a[11][jk]);
    double x=a[3][ij];
    double y=b[3][jk];
    return 4*(ff*a[12][ij]+fa*fb)-4*ff*(y*fb+x*fa)+2*x*y*ff*ff;
}
extern "C" void count(const Row* w,double base,double* out) {
    const auto &a=w[0], &b=w[1], &c=w[2];
    long long elim=0,better=0,loose=0;
    double best=std::numeric_limits<double>::infinity();
    double low=std::numeric_limits<double>::infinity(),high=-1.,margin=1.;
    int mi=-1,mj=-1,mk=-1;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int k=0;k<n;k++){
        int ij=i*n+j,jk=j*n+k,ki=k*n+i;
        double t=base+a[2][ij]+b[2][jk]+c[2][ki]
            +cross(a,b,ij,jk,i*n+k)+cross(b,c,jk,ki,j*n+i)+cross(c,a,ki,ij,k*n+j);
        if(t<best){best=t;mi=i;mj=j;mk=k;}
        better+=t<base;
        double v[3];
        for(int l=0;l<3;l++)v[l]=a[13+l][ij]+b[13+l][jk]+c[13+l][ki];
        double r=2*(v[0]+v[2]-2*v[1]),s=v[2]-v[0]-r;
        double u=r<0.?std::clamp(-s/(2*r),0.,1.):(v[0]<v[2]?1.:0.);
        double bound=v[0]+u*(s+u*r);
        low=std::min(low,bound);high=std::max(high,bound);
        margin=std::min(margin,t-bound);
        elim+=bound>.02000001*.02000001;
        loose+=bound>.02057574*.02057574;
    }
    out[0]=best;out[1]=mi;out[2]=mj;out[3]=mk;out[4]=elim;out[5]=better;
    out[6]=low;out[7]=high;out[8]=margin;out[9]=loose;
}
