#include "native.hpp"

// A deliberately strict family: fixed XOR mask at a cut, no change to
// any measured/reset operand, conditional-coordinate ambiguity, CCX
// nonlinear increment, or individual phase increment in the suffix.
struct Reverse {
    Reader& r; L pos; array<L,10> tail{};
    Reverse(Reader& x):r(x),pos(x.counts[0]) {
        for(int i=2;i<=9;i++)tail[i]=r.P[i].len/4;
    }
    U pop(int i) {
        assert(tail[i]); U v;
        memcpy(&v,r.P[i].ptr+4*(--tail[i]),4); return v;
    }
    Gate step() {
        Gate g; g.op=(unsigned char)r.P[1].ptr[--pos];
        unsigned n=(g.op>>4)&3,k=g.op&127;
        if(n==3) {g.a=pop(2);g.b=pop(3);g.t=pop(4);}
        if(n==2) {g.a=pop(5);g.b=pop(6);}
        if(n==1) g.a=pop(7);
        if((g.op&64)&&k!=6&&k!=7)g.bit=pop(8);
        if(g.op&128)g.cond=pop(9);
        return g;
    }
};
struct Masks{
    using B=bitset<900>;
    vector<B> v;
    int rank;
    Masks(U q,const vector<U>& outputs):v(q),rank(outputs.size()){
        assert(q<=900 && outputs.size()<=900);
        for(size_t i=0;i<outputs.size();i++){assert(v.at(outputs[i]).none());v[outputs[i]].set(i);}
    }
    void require(B constraint){
        if(constraint.none())return;
        size_t p=0;while(!constraint[p])p++;
        for(auto& row:v)if(row[p])row^=constraint;
        --rank;
    }
    void zero(U q){require(v.at(q));}
    void step(Gate g,bool nested,bool check_phase){
        unsigned k=g.op&127;
        bool variable=(g.op&128)||nested;
        switch(k) {
          case 0:case 1:case 6:case 7:case 17:case 64:case 65:case 66:break;
          case 18:case 80:zero(g.a);break;
          case 16:case 19:if(check_phase)zero(g.a);break;
          case 32:if(!check_phase)break;[[fallthrough]];
          case 49:zero(g.a);zero(g.b);break;
          case 33:if(variable)zero(g.a);else v.at(g.b)^=v.at(g.a);break;
          case 34:if(variable)require(v.at(g.a)^v.at(g.b));else swap(v.at(g.a),v.at(g.b));break;
          case 48:if(check_phase){zero(g.a);zero(g.b);zero(g.t);}break;
          case 50:require(v.at(g.b)^v.at(g.t));break;
          default:throw runtime_error("unsupported suffix opcode "+to_string(k));
        }
    }
};
// KMB uses a high-bit mark for quantum register wire IDs.
vector<U> syndrome(const Reader&r){
    map<int,vector<U>> groups;
    for(auto p:r.regs){
        U n,c;memcpy(&n,p.ptr,4);memcpy(&c,p.ptr+4,4);
        string name(p.ptr+8,n);if(name.size()<2||name[0]!='S')continue;
        if(!all_of(name.begin()+1,name.end(),[](unsigned char ch){return isdigit(ch);}))continue;
        vector<U> s;for(U j=0;j<c;j++){U x;memcpy(&x,p.ptr+8+n+4*j,4);assert(x>>31);s.push_back(x&0x7fffffff);}
        groups[stoi(name.substr(1))]=s;
    }
    vector<U> ans;assert(groups.size()==70);
    for(int i=0;i<70;i++){assert(groups[i].size()==12);ans.insert(ans.end(),groups[i].begin(),groups[i].end());}
    return ans;
}
pair<L,L> activeScope(Reader&r,L anchor,U guard) {
    vector<pair<L,U>> st;
    for(L i=0;i<r.counts[0];i++){
        auto g=r.read(i);
        if(g.op==129)st.push_back({i,g.cond});
        if(g.op==1) {
            assert(!st.empty()); auto [j,b]=st.back();st.pop_back();
            if(j<anchor&&anchor<i&&b==guard){r.reset();return {j,i};}
        }
    }
    throw runtime_error("known scope not found");
}
int main(int n,char**v){
    if(n<2)return 2;
    Reader r(v[1]);Reverse it(r);
    vector<U> output=syndrome(r);Masks m(r.Q,output);
    set<L,greater<L>> cuts{r.counts[0]};
    for(int i=2;i<n;i++){L c=stoull(v[i]);assert(c<=it.pos);cuts.insert(c);}
    int scopes=0;
    L knownStart=0,knownEnd=0;
    if(getenv("SCREEN_OUTER_ACTIVE")){
        tie(knownStart,knownEnd)=activeScope(r,393210989,692730);
        cerr<<"Assuming fixed guard b692730=1 in ("<<knownStart<<","<<knownEnd<<")\n";
    }
    bool check_phase=!getenv("SCREEN_IGNORE_PHASE");
    cout<<"kind,cut,dimension,opcode,a,b,t\n";
    for(L cut:cuts){
        while(it.pos>cut&&m.rank){
            auto g=it.step();
            if(g.op==1)scopes++;
            if(g.op==129){assert(scopes>0);scopes--;}
            int old=m.rank;
            bool covered=knownStart<it.pos&&it.pos<knownEnd;
            assert(scopes>=int(covered));
            m.step(g,scopes>int(covered),check_phase);
            if(m.rank!=old)cout<<"drop,"<<it.pos<<","<<m.rank<<","<<+g.op<<","<<g.a<<","<<g.b<<","<<g.t<<"\n";
        }
        cout<<"cut,"<<cut<<","<<m.rank<<",,,,\n";
    }
}
