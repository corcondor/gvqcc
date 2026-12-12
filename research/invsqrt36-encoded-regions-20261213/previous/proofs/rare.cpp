#include <cstdint>
#include <vector>
using namespace std;
extern "C" void detect(int n,const int* x,const int* t,unsigned char* z){
 vector<int> A[1024],B[1024];
 for(int i=0;i<n;i++)((x[i]&(4<<16))?A:B)[t[i]].push_back(x[i]);
 for(int i=0;i<1024;i++)for(int s:A[i])for(int v:B[i])z[s^v]=1;
}
