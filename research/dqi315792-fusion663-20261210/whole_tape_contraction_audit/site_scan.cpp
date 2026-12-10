#include "kmb.hpp"
#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){KMB k(argv[1]);U start=0;int n=0;for(U i=0;i<k.N;i++){I z=k.cols[1][i];if(z==17||z==33||z==34||z==49){if(!n&&z==49){}n+=z==49;}else{
 if(n==99){cout<<start<<" "<<i; for(int l:{100,200,250,274,400,600}){int h=0,c=0,cc=0;for(U j=i;j<min<U>(i+l,k.N);j++){I x=k.cols[1][j]&127;h+=x==80;c+=x==49;cc+=x==48;}cout<<" "<<h<<","<<c<<","<<cc;}cout<<endl;}
 n=0;start=i+1;}}
}
