from native_graph_k5_rank4_local import *
import subprocess
with(t/'K5rank4Signs.dat').open('w')as f:
 for B in V:
  m=len(B);n=len(B[0]);rs=set()
  for j in range(n):
   sx=[i for i,r in enumerate(B)if r[j]==O]
   for size in range(2,len(sx)+1):
    for ids in combinations(sx,size):
     u=null(list(zip(*(B[i]for i in ids))))
     if len(u)!=1 or any(q==O for q in u[0]):continue
     n0=sum(1<<i for i,q in zip(ids,u[0])if sign(q)>0);p0=sum(1<<i for i,q in zip(ids,u[0])if sign(q)<0);assert n0 and p0;rs.add((1<<j,min(n0,p0),max(n0,p0)))
  print(len(rs),file=f)
  for a in sorted(rs):print(*a,file=f)
s=(p/'native_graph_k5_rank4_nine5.cpp').read_text().replace(' bool nums(', (p/'native_graph_k5_rank4_local_rules.hpp').read_text()+'\n bool nums(');s=s.replace('   int match[32];','   if(!localFilter(dom,used))return false;\n   int match[32];').replace('map<unsigned,int>ff;', '''for(int k=0;k<9;k++)for(int i=0;i<n;i++){if(C[i]>>k&1)covers[k]|=1u<<i;if(r[C[i]|(1<<k)]==r[C[i]])spans[k]|=1u<<i;}map<unsigned,int>ff;''').replace('int main(int ac,char**av){assert(ac==8);','int main(int ac,char**av){assert(ac==9);ifstream fk(av[8]);vector<array<unsigned,3>>rules[2];for(auto &rs:rules){int m;fk>>m;while(m--){array<unsigned,3>v;for(auto&i:v)fk>>i;rs.push_back(v);}}assert(fk);').replace('t.D=&A[side];','t.rules=rules[side];t.D=&A[side];').replace('<<t.capdrops<<endl;', '<<t.capdrops<<" "<<t.localdrop<<" "<<t.localtrim<<endl;')
s=s.replace('#include<bits/stdc++.h>','#include<algorithm>\n#include<vector>\n#include<array>\n#include<fstream>\n#include<iostream>\n#include<sstream>\n#include<map>\n#include<set>\n#include<unordered_map>\n#include<cassert>\n#include<cstdint>\n#include<string>');(p/'native_graph_k5_rank4_nine5local.cpp').write_text(s);subprocess.run(['g++','-O2','-g0','--param','ggc-min-expand=4','--param','ggc-min-heapsize=2048','-std=c++17',p/'native_graph_k5_rank4_nine5local.cpp','-o','/tmp/ico9sixpure/r4r59lok'],check=True)
