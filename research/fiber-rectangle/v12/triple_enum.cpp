// Independent check for dimension 9. g++ -std=c++17 -O3 triple_enum.cpp
// Run ./a.out for a support list, ./a.out INPUT to compare against another list
// in the same format (m p 9, then m triples of integers in [0,9)).
#include <algorithm>
#include <array>
#include <cassert>
#ifdef NDEBUG
#error Keep assertions enabled for comparisons
#endif
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
using Triple = array<int,3>;
using Set = array<int,5>; // indices, increasing; unused entries zero
using Action = array<int,165>;
int p,m,N;
vector<Triple> triples;
map<Triple,int> indexOf;
vector<Action> group;
int weight[165][4], pos[165], neg[165];
bool first[165];
Set S;
set<Set> expected;
int countHere,total;

// Include precisely the triples having nonzero weight. Generate the entire
// group on the alphabet: permute pairs, flip any pairs, permute fixed points.
void init() {
    triples.clear(); indexOf.clear(); group.clear();
    for(int i=0;i<9;i++) for(int j=i;j<9;j++) for(int k=j;k<9;k++) {
        Triple t{i,j,k};
        int h=triples.size();
        pos[h]=neg[h]=0;
        for(int r=0;r<p;r++) {
            int w=count(t.begin(),t.end(),2*r)-count(t.begin(),t.end(),2*r+1);
            weight[h][r]=w;
            if(w>0) pos[h]|=1<<r;
            if(w<0) neg[h]|=1<<r;
        }
        if(pos[h]||neg[h]) { first[h]=true; indexOf[t]=h; triples.push_back(t); }
    }
    N=triples.size();
    int q[4]={0,1,2,3},g[9]={0,1,2,3,4,5,6,7,8};
    do {
        for(int mask=0;mask<(1<<p);mask++) {
            for(int i=0;i<2*p;i++) g[i]=2*q[i/2]+((i&1)^((mask>>(i/2))&1));
            do {
                Action a{};
                for(int i=0;i<N;i++) {
                    Triple t=triples[i];
                    for(int &c:t) c=g[c];
                    sort(t.begin(),t.end());
                    a[i]=indexOf.at(t);
                    if(a[i]<i) first[i]=false;
                }
                group.push_back(a);
            } while(next_permutation(g+2*p,g+9));
        }
    } while(next_permutation(q,q+p));
}
Set minimum(Set s,bool testOnly=false) {
    Set best=s;
    for(const auto &g:group) {
        Set t{};
        for(int i=0;i<m;i++) t[i]=g[s[i]];
        for(int j=1;j<m;j++)
            for(int k=j;k>0 && t[k]<t[k-1];k--) swap(t[k],t[k-1]);
        best=min(best,t);
        if(testOnly && best<s) break;
    }
    return best;
}
// Laplace expansion using row/column bit sets. Order <=4; entries <=3.
int det(int rows,int cols) {
    if(!rows) return 1;
    int r=__builtin_ctz(rows),sum=0,sign=1;
    for(int b=cols;b;b&=b-1) {
        int i=__builtin_ctz(b), w=weight[S[i]][r];
        if(w) sum+=sign*w*det(rows&(rows-1),cols^(1<<i));
        sign=-sign;
    }
    return sum;
}
// A basis of m-1 rows has a signed cofactor vector spanning its kernel.
// For a positive circuit, every coordinate must be nonzero of the same sign.
bool circuit(int used) {
    for(int rows=used; rows; rows=(rows-1)&used) {
        if(__builtin_popcount(rows)!=m-1) continue;
        int cof[5];
        for(int i=0;i<m;i++) cof[i]=(i%2?-1:1)*det(rows,((1<<m)-1)^(1<<i));
        if(all_of(cof,cof+m,[](int c){return c==0;})) continue;
        for(int i=0;i<m;i++) if(cof[i]*cof[0]<=0) return false;
        for(int r=0;r<p;r++) {
            int sum=0;
            for(int i=0;i<m;i++) sum+=cof[i]*weight[S[i]][r];
            if(sum) return false;
        }
        return true;
    }
    return false;
}
// In a lex-minimal set the smallest triple must minimize its own orbit:
// moving that triple lower would make the entire sorted set smaller.
void choose(int k,int start,int plus,int minus) {
    if(k<m) {
        assert(k<5);
        for(int i=start;i<=N-(m-k);i++) if(k || first[i]) {
            S[k]=i;
            choose(k+1,i+1,plus|pos[i],minus|neg[i]);
        }
        return;
    }
    // Every occupied weight coordinate needs both signs in a positive sum.
    if(plus!=minus || !circuit(plus) || minimum(S,true)!=S) return;
    ++countHere; ++total; expected.insert(S);
    cout<<m<<' '<<p<<" 9";
    for(int i=0;i<m;i++) for(int c:triples[S[i]])
        cout<<' '<<c;
    cout<<'\n';
}
void compare(const char* path) {
    ifstream in(path);
    assert(in);
    int n,h,d;
    string line;
    while(getline(in,line)) {
        istringstream row(line);
        row>>n>>h>>d; assert(row);
        Set t{};
        assert(h>=1 && h<=4 && n>=2 && n<=h+1 && d==9);
        for(int i=0;i<n;i++) {
            Triple a;
            for(int &c:a) { row>>c; assert(row); }
            if(h==p && n==m) {
                sort(a.begin(),a.end()); t[i]=indexOf.at(a);
            }
        }
        row>>ws; assert(row.eof());
        if(h==p && n==m) {
            int ok=expected.erase(minimum(t)); assert(ok==1);
        }
    }
    assert(in.eof() && expected.empty());
}
int main(int argc,char**argv) {
    assert(argc<=2);
    for(p=1;p<=4;p++) {
        init();
        for(m=2;m<=p+1;m++) {
            S={}; countHere=0; expected.clear();
            choose(0,0,0,0);
            if(argc==2) compare(argv[1]);
            cerr<<p<<' '<<m<<' '<<countHere<<'\n';
        }
    }
    cerr<<"Total "<<total<<'\n';
}
