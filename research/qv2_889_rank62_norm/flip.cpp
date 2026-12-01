// Exact QV2 frozen rank-62 paired GF4096 map. Research only.
#include <array>
#include <vector>
#include <random>
#include <iostream>
#include <fstream>
#include <algorithm>
using namespace std;using T=array<unsigned,3>;
unsigned mul(unsigned a,unsigned b){unsigned r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&4096)a^=0x1053;}return r;}
bool valid(const vector<T>& v){for(int i=0;i<12;i++)for(int j=0;j<12;j++){unsigned s=0;for(T t:v)if((t[0]>>i&1)&&(t[1]>>j&1))s^=t[2];if(s!=(mul(1u<<i,1u<<j)|(mul(1u<<i,mul(1u<<j,1u<<j))<<12)))return false;}return true;}
void reduce(vector<T>&v){for(int i=0;i<(int)v.size();){if(!v[i][0]||!v[i][1]||!v[i][2]){v[i]=v.back();v.pop_back();continue;}bool change=false;for(int j=0;j<i&&!change;j++)for(int k=0;k<3;k++)if(v[i][(k+1)%3]==v[j][(k+1)%3]&&v[i][(k+2)%3]==v[j][(k+2)%3]){v[j][k]^=v[i][k];v[i]=v.back();v.pop_back();i=0;change=true;break;}if(!change)i++;}}
int main(int argc,char**argv){ifstream in(argv[1]);vector<T> orig;T t;while(in>>t[0]>>t[1]>>t[2])orig.push_back(t);if(orig.size()!=62||!valid(orig))return 2;auto v=orig,best=v;mt19937_64 rng(stoull(argv[3]));long long n=stoll(argv[2]),moves=0,splits=0,rest=0;int peak=stoi(argv[4]);for(long long k=0;k<n;k++){if(k%20000==0){v=best;rest++;}int i=rng()%v.size(),j=rng()%v.size(),a=rng()%3;if(i==j)continue;if(v[i][a]!=v[j][a]){if(v.size()>=best.size()+peak||rng()%7)continue;auto z=v[i];if(rng()%2)z[a]=v[j][a];else z[a]=v[j][a]^v[rng()%v.size()][a];if(!z[a]||z[a]==v[i][a])continue;v[i][a]^=z[a];v.push_back(z);splits++;reduce(v);}else{int b=(a+1)%3,c=(a+2)%3;if(rng()%2)swap(b,c);v[i][b]^=v[j][b];v[j][c]^=v[i][c];moves++;reduce(v);}if(v.size()<best.size()){if(!valid(v))return 3;best=v;cerr<<"rank "<<best.size()<<" at "<<k<<"\n";}}if(!valid(best))return 4;cout<<"{\"attempts\":"<<n<<",\"flips\":"<<moves<<",\"splits\":"<<splits<<",\"restarts\":"<<rest<<",\"rank\":"<<best.size()<<",\"terms\":[";for(int i=0;i<(int)best.size();i++){if(i)cout<<",";cout<<"["<<best[i][0]<<","<<best[i][1]<<","<<best[i][2]<<"]";}cout<<"]}\n";}
