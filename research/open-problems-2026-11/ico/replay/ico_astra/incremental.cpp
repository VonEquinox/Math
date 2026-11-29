#include "cadical.hpp"
#include <iostream>
#include <string>
#include <cstdint>
using namespace std;int main(int argc,char**argv){CaDiCaL::Solver s;s.set("quiet",1);int vars=0;const char* e=s.read_dimacs(argv[1],vars);if(e){cerr<<e<<endl;return 1;}int w=stoi(argv[2]),n=stoi(argv[3]),m=stoi(argv[4]);for(int x=1;x<=(n+m)*w;x++)s.freeze(x);char op;while(cin>>op){if(op=='s'){int v=s.solve();cout<<v;if(v==10){for(int l=0;l<w;l++){uint32_t a=0,b=0;for(int i=0;i<n;i++)if(s.val(1+i*w+l)>0)a|=1u<<i;for(int j=0;j<m;j++)if(s.val(1+(n+j)*w+l)>0)b|=1u<<j;cout<<' '<<a<<' '<<b;}}cout<<endl;}else if(op=='a'){int v;do{cin>>v;s.add(v);}while(v);}else return 0;}}
