#include <array>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
namespace PJoint{struct C3{unsigned x=0,y=0;};}
#include "quotient_lut.hpp"
int main(int ac,char**av){assert(ac==2);QL::coords();std::ifstream in(av[1],std::ios::binary);for(int c=0;c<=QL::MAX;c++)in.read((char*)QL::dist[c],QL::M);assert(in&&in.peek()==EOF);assert(QL::dist[0][0]==0);for(int v=1;v<QL::M;v++){int mn=255;for(int e=0;e<21;e++)mn=std::min(mn,(int)QL::dist[0][QL::mov(QL::mov(v,e),e)]);assert(QL::dist[0][v]==1+mn);}for(int c=1;c<=QL::MAX;c++)for(int v=0;v<QL::M;v++){int mn=255;for(int e=0;e<21;e++)mn=std::min(mn,(int)QL::dist[c-1][QL::mov(v,e)]);assert(mn==QL::dist[c][v]);}std::cout<<"PASS all "<<QL::M<<" target classes, 13 complete distance layers; base Bellman in reverse edges and all negative-cost recurrences checked independently from byte table"<<std::endl;}
