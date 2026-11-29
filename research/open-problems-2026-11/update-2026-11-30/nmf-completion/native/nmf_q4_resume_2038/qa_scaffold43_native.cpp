#include <vector>
#include <algorithm>
#include <utility>
#include <iostream>
int P,Q;std::vector<int>R,C,d,e;int bc(int n){return __builtin_popcount((unsigned)n);}
#include "scaffold43_native.hpp"
int main(){while(std::cin>>P>>Q){R.resize(P);C.assign(Q,0);e.assign(Q,0);d.assign(P,0);for(int i=0;i<P;i++){std::cin>>R[i];d[i]=bc(R[i]);for(int j=0;j<Q;j++)e[j]+=!!(R[i]&(1<<j));}scaffold43::init();int bits=0;for(int h=1;h<=P;h++){int i=h-1;for(int j=0;j<Q;j++)if(R[i]>>j&1)C[j]|=1<<i;if(!scaffold43::permit(h))bits|=1<<h;}std::cout<<bits<<"\n";}}
