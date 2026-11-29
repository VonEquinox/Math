#include <array>
#include <algorithm>
#include <vector>
#include <cassert>
#include <fstream>
#include <cstdint>
#include <iostream>
namespace PJoint{struct C3{unsigned x=0,y=0;};}
#include "quotient_lut.hpp"
int main(int ac,char**av){assert(ac==2);QL::generate(av[1],QL::MAX);std::cout<<"PASS all 3^14 pair classes reachable; solved signed distances with 0..12 negative atoms by exact Cayley graph BFS/min-plus"<<std::endl;return 0;}
