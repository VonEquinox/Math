#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <string>
#include <vector>
using namespace std;using K=uint64_t;using T=array<signed char,127>;using S=array<unsigned char,7>;template<typename A>void read0(ifstream&f,A* a,int n){f.read((char*)a,sizeof(A)*n);assert(f);}int main(int ac,char**av){assert(ac>=3);string root=av[1];ifstream f(root+"/local.dat",ios::binary),cube(root+"/small3.bin",ios::binary);int N[3];read0(f,N,3);T D{};read0(f,&D,1);vector<T>H[3];vector<K>G[3];for(int l=0;l<3;l++){H[l].resize(N[l]);G[l].resize(N[l]);read0(f,H[l].data(),N[l]);read0(f,G[l].data(),N[l]);}K old;read0(f,&old,1);int n;read0(f,&n,1);vector<K>allowed(n);read0(f,allowed.data(),n);set<K> can(allowed.begin(),allowed.end());array<S,1701>slices{};read0(f,slices.data(),1701);vector<unsigned char>OK(279936);read0(cube,OK.data(),279936);
 for(int g=2;g<ac;g++){int c=atoi(av[g]);ifstream q(root+"/live"+to_string(c)+".npy",ios::binary);bool full=bool(q);vector<int>ls;if(full){char m[10];q.read(m,10);int ln=(unsigned char)m[8]+256*(unsigned char)m[9];q.seekg(ln,ios::cur);int s;while(q.read((char*)&s,4))ls.push_back(s);}else{for(int i=0;i<N[0]*N[2];i++)ls.push_back(i);}ofstream out(root+"/local"+to_string(c)+".i32",ios::binary);int gr=0,points=0,local=0;vector<S>sl(slices.begin(),slices.end());array<int,1701>fails{};int visits=0;
 for(int h:ls){int a=h/N[2],b=h%N[2];if(!can.count(old+G[0][a]+G[1][c]+G[2][b]))continue;gr++;array<int,127>need{};bool bad=0;for(int i=0;i<127;i++){need[i]=max(0,D[i]-H[0][a][i]-H[1][c][i]-H[2][b][i]);if(need[i]>5){bad=1;break;}}if(bad)continue;points++;for(int j=0;j<1701;j++){int v=0;for(int k=6;k>=0;k--)v=6*v+need[sl[j][k]];if(!OK[v]){bad=1;fails[j]++;if(j>=8)swap(sl[j],sl[j/2]);break;}}if(bad)continue;out.write((char*)&h,4);local++;}
 cout<<"conditional actual 9/14 designated original rows: center "<<c<<" counted "<<ls.size()<<" fourD cut-graph eligible "<<gr<<" individual point "<<points<<" all 1701 actual three-dimensional sections of remaining five "<<local<<endl;}}
