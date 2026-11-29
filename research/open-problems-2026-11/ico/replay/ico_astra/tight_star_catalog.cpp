#include <bits/stdc++.h>
using namespace std;int main(){int nr;cin>>nr;int V[32][30],T[32][30],R[6][6];for(auto&r:V)for(int&x:r)cin>>x;for(auto&r:T)for(int&x:r)cin>>x;for(auto&r:R)for(int&x:r)cin>>x;ofstream o("/tmp/ico_starcounts.bin",ios::binary);long long N=0;for(int z=0;z<nr;z++){unsigned a,b;cin>>a>>b;vector<int>I,J;for(int i=0;i<32;i++)if(a>>i&1)I.push_back(i);for(int j=0;j<30;j++)if(b>>j&1)J.push_back(j);short base[10]={};for(int i:I)for(int j:J){assert(V[i][j]>=0);base[T[i][j]]++;}
 for(int f:I){short count[10];copy(base,base+10,count);for(int i:I){int mn=99;for(int j:J)mn=min(mn,R[V[i][j]][V[f][j]]);for(int j:J)if(R[V[i][j]][V[f][j]]==mn)count[T[i][j]]++;}o.write((char*)count,sizeof(count));N++;}
 for(int c:J){short count[10];copy(base,base+10,count);for(int j:J){int mn=99;for(int i:I)mn=min(mn,R[V[i][j]][V[i][c]]);for(int i:I)if(R[V[i][j]][V[i][c]]==mn)count[T[i][j]]++;}o.write((char*)count,sizeof(count));N++;}
 }cerr<<N<<" genuine per-component numeric tight stars."<<endl;}
