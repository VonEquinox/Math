#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U x){return __builtin_popcountll(x);}
int main(int ac,char**av){unordered_set<uint32_t> non;vector<uint32_t>cut;
 ifstream f("masks5.txt");uint32_t a;while(f>>a){if(pc(a)==16){cut.push_back(a);continue;}uint32_t u=a;for(;;){non.insert(u);if(!u)break;u=(u-1)&a;}}assert(cut.size()==15);
 vector<int>vs;for(int i=1;i<128;i++)if(pc(i)<=3)vs.push_back(i);
 vector<int>ed;vector<array<uint32_t,63>>trans;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
  ed.push_back((1<<i)|(1<<j));array<uint32_t,63>t{};for(int z=0;z<63;z++){int x=vs[z];if((x>>i^x>>j)&1)continue;
   int m=(x&((1<<j)-1))|((x>>(j+1))<<j);if(m&32)m^=63;assert(m>0&&m<=31);t[z]=1u<<(m-1);}trans.push_back(t);}
 ifstream fc("nonedge.bin",ios::binary);ofstream out("forced5.bits",ios::binary);U m;int n=0;while(fc.read((char*)&m,8)){uint32_t flags=0;
  for(int i=0;i<21;i++){uint32_t h=0;for(U z=m;z;z&=z-1)h|=trans[i][__builtin_ctzll(z)];if(!non.count(h)){bool covered=false;for(uint32_t a:cut)if((a&h)==h)covered=true;assert(covered);flags|=1u<<i;}}
  out.write((char*)&flags,4);n++;}assert(n==223538);cout<<"five-dimensional nonedge subtraces "<<non.size()<<", six-dimensional columns scanned "<<n<<", marked contractions 21"<<endl;
}
