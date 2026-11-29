// For each six-dimensional plane and each marked pair, record the 5D cut
// envelopes it admits and whether a non-cut 5D maximal envelope also exists.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U x){return __builtin_popcountll(x);}
int main(){unordered_set<uint32_t>non;vector<uint32_t>cuts;for(int u=0;u<6;u++)for(int v=u+1;v<6;v++){uint32_t m=0;for(int x=1;x<32;x++)if((x>>u^x>>v)&1)m|=1u<<(x-1);cuts.push_back(m);}
 uint32_t a;ifstream f("masks5.txt");while(f>>a){if(pc(a)==16)continue;for(uint32_t z=a;;z=(z-1)&a){non.insert(z);if(!z)break;}}
 vector<int>vs;for(int i=1;i<128;i++)if(pc(i)<=3)vs.push_back(i);
 vector<array<uint32_t,63>>tr;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
 array<uint32_t,63>t{};for(int z=0;z<63;z++){int x=vs[z];if((x>>i^x>>j)&1)continue;int m=(x&((1<<j)-1))|((x>>(j+1))<<j);if(m&32)m^=63;t[z]=1u<<(m-1);}tr.push_back(t);}
 unordered_map<uint32_t,uint16_t>cache;ifstream fc("nonedge.bin",ios::binary);ofstream out("cutext5.bin",ios::binary);U m;while(fc.read((char*)&m,8)){uint16_t col[21];
 for(int i=0;i<21;i++){uint32_t h=0;for(U z=m;z;z&=z-1)h|=tr[i][__builtin_ctzll(z)];auto it=cache.find(h);if(it==cache.end()){uint16_t arr=non.count(h)?0x8000:0;for(int q=0;q<15;q++)if((cuts[q]&h)==h)arr|=1u<<q;assert(arr);it=cache.emplace(h,arr).first;}col[i]=it->second;}
 out.write((char*)col,sizeof(col));}cout<<"unique restriction patterns "<<cache.size()<<endl;
}
