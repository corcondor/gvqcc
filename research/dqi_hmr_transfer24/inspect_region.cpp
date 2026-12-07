#include "kmb.hpp"
#include <bits/stdc++.h>
using namespace std;int main(int argc,char**argv){KMB k("parent.kmb");U lo=stoull(argv[1]),hi=stoull(argv[2]);for(U i=0;i<hi;i++){Op o=k.next(i);if(i<lo)continue;cout<<i<<" "<<o.raw<<" "<<o.a<<" "<<o.b<<" "<<o.t<<" "<<o.m<<" "<<o.c<<"\n";}}
