#include <cstdint>
extern "C" void fwht(int64_t *v, int n) {
 for(int h=1;h<n;h*=2)
  for(int j=0;j<n;j+=2*h)
   for(int i=j;i<j+h;i++){
    int64_t a=v[i],b=v[i+h]; v[i]=a+b; v[i+h]=a-b;
   }
}
