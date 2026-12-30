// Subset DP. One row is chosen in each participating group.
// The edge sum includes each individual Gram error and drops cross terms.
#include <algorithm>
#include <cstdint>
#include <limits>
#include <vector>
constexpr int n=127, g=9, nn=n*n, N=n*g;
using Real=double;
extern "C" void tour(const Real* costs, Real* score, int* path){
    const Real inf=std::numeric_limits<Real>::infinity();
    std::fill(score,score+10,inf);
    for(int a=0;a<g-1;++a){
        int m=g-a-1;
        std::vector<int> state((1<<m)*m,-1);
        int count=0;
        for(int u=1;u<(1<<m);++u)for(int b=0;b<m;++b)if(u>>b&1)
            state[u*m+b]=count++;
        std::vector<Real> dp(count*nn,inf);
        for(int u=1;u<(1<<m);++u){
            int len=1+__builtin_popcount(unsigned(u));
            for(int b=0;b<m;++b)if(u>>b&1){
                int rb=n*(b+1+a);
                int off=state[u*m+b]*nn;
                if(len==2)for(int i=0;i<n;++i)for(int j=0;j<n;++j)
                    dp[off+n*i+j]=costs[(a*n+i)*N+rb+j];
                // The predecessor is recovered in a separate pass.
                else{
                    int mask=u^(1<<b);
                    for(int c=0;c<m;++c)if(mask>>c&1){
                        int rc=n*(c+1+a);
                        const Real* old=dp.data()+state[mask*m+c]*nn;
                        for(int i=0;i<n;++i){
                            Real* row=dp.data()+off+n*i;
                            for(int k=0;k<n;++k){
                                Real v=old[n*i+k];
                                const Real* edge=costs+(rc+k)*N+rb;
                                for(int j=0;j<n;++j)row[j]=std::min(row[j],v+edge[j]);
                            }
                        }
                    }
                }
                for(int i=0;i<n;++i)for(int j=0;j<n;++j){
                    Real value=dp[off+n*i+j]+costs[(rb+j)*N+a*n+i];
                    if(value<score[len]){
                        score[len]=value;
                        path[10*len]=a*n+i;
                        path[10*len+len-1]=rb+j;
                        int mask=u,last=b,tip=rb+j;
                        for(int h=len-2;h>=1;--h){
                            mask^=1<<last;
                            Real best=inf;
                            int pick=-1,tail=-1;
                            for(int c=0;c<m;++c)if(mask>>c&1){
                                int rc=n*(c+1+a);
                                for(int k=0;k<n;++k){
                                    Real v=dp[state[mask*m+c]*nn+n*i+k]+costs[(rc+k)*N+tip];
                                    if(v<best){best=v;pick=c;tail=rc+k;}
                                }
                            }
                            last=pick;tip=tail;
                            path[10*len+h]=tip;
                        }
                    }
                }
            }
        }
    }
}
