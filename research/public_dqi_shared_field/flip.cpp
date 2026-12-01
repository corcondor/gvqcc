#include <array>
#include <algorithm>
#include <iostream>
#include <random>
#include <vector>
#include <cstdint>
using namespace std;
using T=array<int,3>;
int mul(int a,int b){int r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&8)a^=11;}return r;}
vector<T> initial(int m){vector<T> a;for(int k=0;k<m;k++){int co[3];for(int i=0;i<3;i++)co[i]=mul(1<<i,1<<i);for(int i=0;i<3;i++)for(int j=i+1;j<3;j++){int c=mul(1<<i,1<<j);co[i]^=c;co[j]^=c;a.push_back({((1<<i)|(1<<j))<<(3*k),(1<<i)|(1<<j),c<<(3*k)});}for(int i=0;i<3;i++)if(co[i])a.push_back({1<<(3*k+i),1<<i,co[i]<<(3*k)});}return a;}
bool verify(const vector<T>&a,int m){for(int i=0;i<3*m;i++)for(int j=0;j<3;j++){int z=0;for(auto t:a)if(((t[0]>>i)&1)&&((t[1]>>j)&1))z^=t[2];if(z!=(mul(1<<(i%3),1<<j)<<(3*(i/3))))return false;}return true;}
void reduce(vector<T>&a){bool change=true;while(change){change=false;for(int i=0;i<(int)a.size()&&!change;i++){if(!a[i][0]||!a[i][1]||!a[i][2]){a.erase(a.begin()+i);change=true;break;}for(int j=i+1;j<(int)a.size()&&!change;j++)for(int k=0;k<3;k++){if(a[i][(k+1)%3]==a[j][(k+1)%3]&&a[i][(k+2)%3]==a[j][(k+2)%3]){a[i][k]^=a[j][k];a.erase(a.begin()+j);change=true;break;}}}}}
int main(int argc,char**argv){int m=atoi(argv[1]);long long steps=atoll(argv[2]);mt19937_64 rng(stoull(argv[3]));auto orig=initial(m),best=orig,a=orig; if(!verify(a,m))return 2;long long flips=0,restarts=0;for(long long it=0;it<steps;it++){if(it%100000==0){a=best;restarts++;} int i=rng()%a.size(),j=rng()%a.size(),k=rng()%3;if(i==j||a[i][k]!=a[j][k])continue; int p=(k+1)%3,q=(k+2)%3; a[i][p]^=a[j][p]; a[j][q]^=a[i][q];flips++;reduce(a);if(a.size()<best.size()){if(!verify(a,m))return 3;best=a;cerr<<"new rank "<<a.size()<<" at "<<it<<"\n";}}if(!verify(best,m))return 4;cout<<"{\"banks\":"<<m<<",\"attempts\":"<<steps<<",\"flips\":"<<flips<<",\"restarts\":"<<restarts<<",\"rank_initial\":"<<orig.size()<<",\"rank_best\":"<<best.size()<<",\"terms\":[";for(int i=0;i<(int)best.size();i++){if(i)cout<<",";cout<<"["<<best[i][0]<<","<<best[i][1]<<","<<best[i][2]<<"]";}cout<<"]}\n";}
