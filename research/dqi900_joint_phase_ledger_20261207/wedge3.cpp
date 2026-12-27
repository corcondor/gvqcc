#include <bits/stdc++.h>
using namespace std;using U=uint64_t;
int main(){ifstream d("wedge_dict.tsv");vector<U> v;unordered_set<U> set;U a;int b,c,e;while(d>>a>>b>>c>>e)v.push_back(a),set.insert(a);cerr<<"D "<<v.size()<<"\n";vector<U> p;p.reserve(v.size()*(v.size()-1)/2);for(size_t i=0;i<v.size();i++)for(size_t j=0;j<i;j++)p.push_back(v[i]^v[j]);sort(p.begin(),p.end());p.erase(unique(p.begin(),p.end()),p.end());cerr<<"pair unique "<<p.size()<<"\n";
 ifstream t("wedge_targets.tsv");int family,mask;U z;int n=0;while(t>>family>>mask>>z){for(auto a:v){if(binary_search(p.begin(),p.end(),a^z)){for(auto b:v)if(b!=a&&set.contains(a^b^z)&&a^b^z!=a&&a^b^z!=b){cout<<family<<" "<<mask<<" "<<a<<" "<<b<<" "<<(a^b^z)<<"\n";n++;break;}break;}}}
 cerr<<"witnesses "<<n<<"\n";}
