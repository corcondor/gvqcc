#include "native.hpp"
// Count exact expected paid for a serialized tape with single fair guards.
int main(int argc,char**argv){assert(argc==2);Reader r(argv[1]);vector<int> known(r.B,0);
vector<unsigned> st;uint64_t unconditional=0,half=0,pushes=0,hmrs=0;
for(uint64_t i=0;i<r.counts[0];i++){
 auto g=r.read(i);unsigned op=g.op&127;
 if(g.op==129){assert(st.empty());assert(g.cond<r.B&&known[g.cond]==1);st.push_back(g.cond);pushes++;continue;}
 if(g.op==1){assert(st.size()==1);st.pop_back();continue;}
 if(op==80||op==64||op==65||op==66){assert(g.bit<r.B);assert(st.empty()||g.bit!=st.back());if(!(g.op&128)&&st.empty()){if(op==80){known[g.bit]=1;hmrs++;}else if(op==64)known[g.bit]=0;else known[g.bit]=2;}else if(op==64&&known[g.bit]==0){}else known[g.bit]=2;}
 if(op==48||op==49||op==50){assert(!(g.op&128));if(st.empty())unconditional++;else half++;}
}
assert(st.empty()&&unconditional+half==r.counts[1]);cout<<"{\"unconditional_paid\":"<<unconditional<<",\"half_paid\":"<<half<<",\"static_paid\":"<<(unconditional+half)<<",\"twice_expected_paid\":"<<(2*unconditional+half)<<",\"pushes\":"<<pushes<<",\"unconditional_hmr\":"<<hmrs<<"}\n";
}
