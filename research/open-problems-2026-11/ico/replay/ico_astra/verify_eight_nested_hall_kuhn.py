"""Genuine independent 19-source Hall filter. No original circuit determinants for physical shore signs and no union-find rank formula needed: enumerate projected loops, opposite pairs via whole semicircle signatures, positive triples via absence of a tangent open halfplane, then directly compute maximum matching by augmenting paths. All true lex axes encoded by sign(2 sign(det anchor)+ sign(det secondary))."""
from pathlib import Path
import tempfile,subprocess,sys
h=Path(__file__).resolve().parent
def gen():
 s=(h/'eight_native_circuit_grid.cpp').read_text();a=s.index(' out<<ix<<" "<<N;');s=s[:a]+'''
 using Mat=array<array<int,8>,8>;set<Mat>Z;for(int i=0;i<8;i++){for(int j=0;j<8;j++)if(i!=j)for(int ss:{-1,1}){Mat M;for(int u=0;u<8;u++)for(int v=0;v<8;v++){int d=2*q[i][u][v]+ss*q[j][u][v];M[u][v]=(d>0)-(d<0);}Mat A=M;for(auto&r:A)for(auto&u:r)u=-u;Z.insert(max(A,M));}Mat M;for(int u=0;u<8;u++)for(int v=0;v<8;v++)M[u][v]=q[i][u][v];Z.insert(M);}
 int rk=100,org=0;for(auto&M:Z){int t[11][11]{},loop[11]{},sat=0;vector<int>atoms;for(int i=0;i<11;i++)for(int j=0;j<11;j++)if(g[i]>=0&&g[j]>=0)t[i][j]=M[g[i]][g[j]]*sg[i]*sg[j];for(int i=10;i>=0;i--){loop[i]=all_of(t[i],t[i]+11,[](int x){return !x;});if(loop[i])atoms.push_back(1<<i);}
 for(int i=1;i<11;i++)if(!loop[i])for(int j=0;j<i;j++)if(!loop[j]&&!t[i][j]){bool opp=true;for(int k=0;k<11;k++)opp&=(t[i][k]==-t[j][k]);if(opp)atoms.push_back((1<<i)|(1<<j));}
 for(int i=0;i<11;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++)if(t[i][j]&&t[i][k]&&t[j][k]&&t[i][j]!=t[i][k]&&t[j][i]!=t[j][k]&&t[k][i]!=t[k][j])atoms.push_back((1<<i)|(1<<j)|(1<<k));assert(atoms.size()<64);
 vector<vector<int>>adj(N);for(int e=0;e<N;e++){for(int a=0;a<atoms.size();a++)if((atoms[a]&orig[e])==atoms[a])adj[e].push_back(a);assert(adj[e].size()==1||adj[e].size()==2);if(adj[e].size()==1)assert(atoms[adj[e][0]]==orig[e]);else assert((atoms[adj[e][0]]|atoms[adj[e][1]])==orig[e]);}
 vector<int>match(atoms.size(),-1);auto visit=[&](auto&&self,int i,unsigned long long&seen)->bool{for(int j:adj[i])if(!(seen>>j&1)){seen|=1ull<<j;if(match[j]<0||self(self,match[j],seen)){match[j]=i;return true;}}return false;};for(int e=N-1;e>=0;e--){unsigned long long seen=0;if(visit(visit,e,seen))sat++;}rk=min(rk,sat);if(rk<19)break;
 }out<<ix<<" "<<rk<<"\\n";rows++;}cout<<"PASS independent unsigned-semicircle reciprocal incident atom count, lex determinants, literal Kuhn maximum matching, raw "<<rows<<endl;}
''';return s
def run():
 with tempfile.TemporaryDirectory()as td:
  t=Path(td);f=t/'a.cpp';e=t/'a';f.write_text(gen());subprocess.run(['g++','-O3','-std=c++17',f,'-o',e],check=True);subprocess.run([e,h/'eight_sign_three.dat',h/'eight_raw_30.dat',h/'eight_provenance_30.dat',h/'eight_0715_remaining.dat',h/'eight_independent_hall_kuhn.dat'],check=True)
 from collections import defaultdict,Counter
 A=defaultdict(list);B=defaultdict(list)
 for p in h.glob('eight_hall_?.dat'):
  for l in p.open():z=list(map(int,l.split()));A[z[0]].append(z[1]==0)
 for l in(h/'eight_independent_hall_kuhn.dat').open():i,k=map(int,l.split());B[i].append(k<19)
 assert set(A)==set(B)and all(len(A[i])==len(B[i])for i in A)
 common={i for i in A if all(A[i])and all(B[i])};missing0=[(i,j)for i in A for j,(x,y)in enumerate(zip(A[i],B[i]))if x!=y];(h/'eight_hall_merged_exclusions.dat').write_text(' '.join(map(str,sorted(common)))+'\n')
 print('PASS independent Kuhn filtered restricted',len(B),'canonical dictionaries /',sum(map(len,B.values())),'signed, raw obstructed by exact Hall alone',sum(sum(k)for k in B.values()),'fully dead with both methods',len(common),'row differences with fuller known geometry',len(missing0),flush=True)
if __name__=='__main__':run()
