#include <cadical.hpp>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <array>
#include <chrono>
#include <fstream>
#include <iostream>
#include <cassert>
using namespace std;
int main(int ac,char**av){assert(ac==6);CaDiCaL::Solver s;s.set("quiet",1);int n=0;auto err=s.read_dimacs(av[1],n,1);if(err){cerr<<err<<endl;return 2;}ifstream f(av[2]);int raw,id;vector<pair<int,int>>L;while(f>>raw>>id){L.push_back({raw,id});s.freeze(id);}int cap=atoi(av[3]);ofstream live(av[4],ios::app),out(av[5],ios::app);int sad=0,neg=0;cout<<"physical nine-label conditional SAT candidate scout "<<n<<" variables, "<<L.size()<<" actual cap orbit cases, "<<cap<<" conflicts per try"<<endl;for(auto [q,l]:L){s.assume(l);s.limit("conflicts",cap);auto t=chrono::steady_clock::now();int r=s.solve();auto ms=chrono::duration_cast<chrono::milliseconds>(chrono::steady_clock::now()-t).count();live<<q<<" "<<l<<" "<<r<<" "<<ms<<endl;if(r==10){out<<q<<" "<<n;for(int v=1;v<=n;v++)if(s.val(v)>0)out<<" "<<v;out<<" 0"<<endl;++sad;}if(r==20)++neg;}cout<<"scout finished SAT "<<sad<<" UNSAT "<<neg<<" UNKNOWN "<<L.size()-neg-sad<<" (independent DRAT still required for any reported excluded orbit)"<<endl;}
