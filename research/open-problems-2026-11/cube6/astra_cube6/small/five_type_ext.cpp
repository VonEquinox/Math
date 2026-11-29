// Compute every envelope TYPE, not just any single chosen enlargement, after
// identifying any two seven-label coordinates.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U a){return __builtin_popcountll(a);}
int main(){using T=array<int,3>;vector<T>ty;vector<pair<unsigned,T>>tr;ifstream ma("masks5.txt");unsigned m;
 while(ma>>m){T t{};for(int i=0;i<31;i++)if(m>>i&1)t[min(pc(i+1),6-pc(i+1))-1]++;tr.emplace_back(m,t);ty.push_back(t);}
 sort(ty.begin(),ty.end());ty.erase(unique(ty.begin(),ty.end()),ty.end());assert(ty.size()==26&&tr.size()==2629);
 map<T,int>code;ofstream catalogue("type5.layers");for(int i=0;i<(int)ty.size();i++){code[ty[i]]=i;catalogue<<i<<" "<<ty[i][0]<<" "<<ty[i][1]<<" "<<ty[i][2]<<endl;}
 unordered_map<unsigned,unsigned>en;for(auto [v,t]:tr){unsigned bit=1u<<code[t];for(unsigned z=v;;z=(z-1)&v){en[z]|=bit;if(!z)break;}}
 vector<int>vs;for(int i=1;i<128;i++)if(pc(i)<=3)vs.push_back(i);vector<array<unsigned,63>>to;
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){array<unsigned,63>v{};for(int q=0;q<63;q++){int x=vs[q];if((x>>i^x>>j)&1)continue;int m=(x&((1<<j)-1))|((x>>(j+1))<<j);if(m&32)m^=63;v[q]=1u<<(m-1);}to.push_back(v);}
 unordered_set<unsigned>used;ifstream sf("nonedge.bin",ios::binary);ofstream co("typeext5.bin",ios::binary);U a;while(sf.read((char*)&a,8)){array<unsigned,21>w;
 for(int i=0;i<21;i++){unsigned r=0;for(U z=a;z;z&=z-1)r|=to[i][__builtin_ctzll(z)];auto it=en.find(r);assert(it!=en.end());used.insert(r);w[i]=it->second;}
 co.write((char*)w.data(),sizeof(w));}
 cout<<"all projected subtraces "<<used.size()<<"; five-dimensional signatures "<<ty.size()<<"; universal extendable subtraces "<<en.size()<<endl;return 0;}
