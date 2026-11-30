#include "../dqi900_score/vendor/native.hpp"
// Exact physical opcode groups. No semantic stage names are inferred here.
int main(int argc,char**argv){assert(argc==3);Reader r(argv[1]);assert(r.Q==900&&r.counts[0]==495745960);vector<Gate>recent;vector<L>positions;L hmr=0,last_hmr=0;struct Run{L start,end,leaves,HMR;};vector<Run>runs;Run current{};L trailing_ccx=0,ccx_start=0;
 for(L i=0;i<r.counts[0];i++){auto g=r.read(i);int op=g.op&127;if(op==80)hmr++;
  if(op==49){if(trailing_ccx==0)ccx_start=i;trailing_ccx++;}
  else if(op==48||op==50){
   if(op==48&&trailing_ccx==10){if(current.leaves==0){current={ccx_start,i+1,1,0};last_hmr=hmr;}else{current.end=i+1;current.leaves++;current.HMR=hmr-last_hmr;}}
   else if(current.leaves){runs.push_back(current);current={};}
   trailing_ccx=0;
  }
 }
 if(current.leaves)runs.push_back(current);sort(runs.begin(),runs.end(),[](auto a,auto b){return a.leaves>b.leaves;});ofstream o(argv[2]);o<<"{\"scope\":\"Maximal paid-opcode runs of ten CCX followed by one CCZ; physical indices, not a compiler stage proof\",\"runs\":[";bool comma=false;
 for(auto x:runs)if(x.leaves>=8){if(comma)o<<",";comma=true;o<<"{\"start\":"<<x.start<<",\"end\":"<<x.end<<",\"repetitions\":"<<x.leaves<<",\"static_paid\":"<<x.leaves*11<<",\"interior_HMR\":"<<x.HMR<<"}";}o<<"]}\n";assert(o);
}
