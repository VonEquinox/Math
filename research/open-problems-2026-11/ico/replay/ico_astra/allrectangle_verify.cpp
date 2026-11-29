#include <fstream>
#include <iostream>
#include <vector>
#include <cassert>
#include <cstdint>
int main(int argc,char**argv){std::ifstream f(argv[1]);int n,m;f>>n>>m;assert(m==32);uint32_t sm[32];for(auto &v:sm)f>>v;unsigned tab[32][5][64];for(auto&r:tab)for(auto&b:r)for(auto&z:b)f>>z;int valid=0,best=0,tight=0;while(n--){uint32_t c;f>>c;if(!c)continue;int used=0,load=0;for(int j=0;j<32;j++)if((c&sm[j])==c){used++;for(int s=0;s<5;s++)load+=tab[j][s][(c>>(6*s))&63];}if(!used)continue;valid++;if(load>best){best=load;tight=1;}else if(load==best)tight++;}assert(valid==1509714&&best==907);std::cout<<"VERIFIED: all "<<valid<<" maximal rectangles checked; maximum load "<<best<<" attained by "<<tight<<"; every arbitrary 11-cover has at least (6660+120*35-11*907)/35=883/35>25 private cells in the 120 triangle-ring cells.\n";}
