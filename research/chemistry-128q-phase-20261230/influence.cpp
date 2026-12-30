// Test the public readout after all nonempty substitutions of one window,
// packing 64 valid address/direction pairs into each CPU word.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>
#include <stdexcept>
using namespace std;
using U=uint64_t;
constexpr int Max=256;
struct Step { vector<int> x,y,z; };
struct Bank {
    int n,rows;
    vector<Step> ops;
    vector<vector<U>> u,v;
    vector<U> out;
    vector<char> terminal;
    Bank(){
        cin>>n>>rows;
        if(!cin || n<1 || n>Max || rows<1)throw runtime_error("invalid dimensions");
        ops.resize(n);terminal.assign(n,1);
        out.resize(n);u.resize(n,vector<U>(rows));v=u;
        for(int j=0;j<n;++j){
            cin>>out[j];
            for(auto &x:u[j]) cin>>x;
            for(auto &x:v[j]) cin>>x;
            int a,b;cin>>a>>b;
            for(int i=0;i<a+b;++i){
                int p;cin>>p;
                if(p<0 || p>=j)throw runtime_error("invalid dependency");
                (i<a?ops[j].x:ops[j].y).push_back(p);terminal[p]=0;
            }
        }
        if(!cin)throw runtime_error("bad input");
    }
    // Changes relative to the original product values. A free slot can be
    // forced to either value even when another free slot affects its inputs.
    vector<U> run(const vector<int> &slots)const{
        int m=slots.size(),lo=slots.front();
        vector<U> bad(rows);
        U d[Max]={},raw[46];int order[Max];
        fill(order,order+n,-1);
        vector<int> active,leaves;
        for(int j:slots)(terminal[j]?leaves:active).push_back(j);
        for(int i=0;i<int(active.size());i++)order[active[i]]=i;
        vector<U> leaf{0};
        for(int j:leaves){
            int size=leaf.size();
            for(int i=0;i<size;i++)leaf.push_back(leaf[i]^out[j]);
        }
        if(count(leaf.begin(),leaf.end(),U(0))>1)return vector<U>(rows,~U(0));
        if(active.empty())return bad;
        // Compile the affected part of the suffix once, including all products
        // that could possibly depend on a changed earlier product.
        vector<int> affected;
        bool reach[Max]={};
        for(int j=lo;j<n;j++){
            bool ok=(order[j]>=0);
            for(int i:ops[j].x)ok|=reach[i];
            for(int i:ops[j].y)ok|=reach[i];
            if(ok){reach[j]=true;affected.push_back(j);}
        }
        vector<Step> keep(n);
        for(int j:affected){
            for(int i:ops[j].x)if(reach[i])keep[j].x.push_back(i);
            for(int i:ops[j].y)if(reach[i])keep[j].y.push_back(i);
            for(U z=out[j];z;z&=z-1)keep[j].z.push_back(__builtin_ctzll(z));
        }
        // The zero active substitution was already handled by the leaf test.
        for(int s=1;s<(1<<active.size());s++){
            for(int b=0;b<rows;b++){
                if(bad[b]==~U(0))continue;
                fill(raw,raw+46,0);
                for(int j:affected){
                    U t=0;
                    if(order[j]>=0)t=U(0)-U((s>>order[j])&1);
                    else {
                        U x=0,y=0;
                        for(int i:keep[j].x)x^=d[i];
                        for(int i:keep[j].y)y^=d[i];
                        t=(x&v[j][b])^(y&(u[j][b]^x));
                    }
                    d[j]=t;
                    for(int i:keep[j].z)raw[i]^=t;
                }
                for(U h:leaf){
                    U mismatch=0;
                    for(int i=0;i<46;i++){
                        mismatch|=raw[i]^(U(0)-((h>>i)&1));
                        if(mismatch==~U(0))break;
                    }
                    bad[b]|=~mismatch;
                }
            }
        }
        return bad;
    }
};
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    Bank bank;
    int cnt;cin>>cnt;
    vector<vector<int>> sets(cnt);
    for(auto &v:sets){int n;cin>>n;if(!cin||n<1||n>18)throw runtime_error("set size");v.resize(n);for(auto &x:v)cin>>x;}
    vector<vector<U>> results(cnt);
    #pragma omp parallel for schedule(dynamic,16)
    for(int i=0;i<cnt;i++)results[i]=bank.run(sets[i]);
    for(auto &r:results){for(U x:r)cout<<x<<' '; cout<<'\n';}
}
