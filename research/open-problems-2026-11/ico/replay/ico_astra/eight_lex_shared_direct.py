"""Use additional real contraction axes u_a ± epsilon u_b, good for ANY realization by finite lexicographic signs. For each raw dictionary the same 30 Booleans choose its true native positive circuits for ALL such axes. A cutoff is never an exclusion."""
from pathlib import Path
import subprocess,tempfile,sys
import eight_width11_nested_capacity as W
h=Path(__file__).resolve().parent
def source():
 old=(h/'eight_native_circuit_grid.cpp').read_text();solver=W.source();mon=solver[solver.index('int Cp('):solver.index('int main(')]
 # A fast conservative separator: all full shores, or delete up to 3 source rows on shores <=16, or up to 2 otherwise. Never relies on completeness for successful cuts.
 x=mon.index('const vector<U>&choices(');y=mon.index('void separate(',x)
 mon=mon[:x]+"""const vector<U>&choices(int n){if(subcache.count(n))return subcache[n];set<U>r;U a=(1ull<<n)-1;r.insert(a);if(n<=5){for(U t=1;t<=a;t++)r.insert(t);}else{for(int i=0;i<n;i++){U u=1ull<<i;r.insert(u);r.insert(a^u);for(int j=0;j<i;j++){U w=u|(1ull<<j);r.insert(w);r.insert(a^w);if(n<=14)for(int k=0;k<j;k++){r.insert(w|(1ull<<k));r.insert(a^(w|(1ull<<k)));}}}}r.erase(0);return subcache[n]=vector<U>(r.begin(),r.end());}
"""+mon[y:]
 a=old.index('struct Verdict');old=old[:a]+'using U=unsigned long long;int pc(U z){return __builtin_popcountll(z);}int lo(U z){return __builtin_ctzll(z);}\n'+mon+old[a:]
 old=old.replace('assert(ac==6);','assert(ac==8);int shard=atoi(av[6]),num=atoi(av[7]);').replace('if(!want.count(ix))continue;','if(!want.count(ix)||ix%num!=shard)continue;')
 a=old.index(' out<<ix<<" "<<N;');b=old.index('for(int i=0;i<11;i++)for(int j=0;',a)
 old=old[:a]+""" using Mat=array<array<int,8>,8>;set<Mat>GG;for(int ai=0;ai<8;ai++)for(int aj=0;aj<8;aj++)if(ai!=aj)for(int ss:{-1,1}){Mat D;for(int i=0;i<8;i++)for(int j=0;j<8;j++)D[i][j]=q[ai][i][j]?q[ai][i][j]:ss*q[aj][i][j];Mat A=D;for(auto&r:A)for(auto&x:r)x=-x;GG.insert(min(D,A));}
 U ALL=(1ull<<N)-1,SH=0;for(int i=0;i<N;i++)if(pc(orig[i])<=3)SH|=1ull<<i;map<U,int>cut;bool scalar=false;int na=0;
 for(auto&D:GG){vector<pair<int,int>>ic;int cap=0,dt[11][11]{},z[3]{};for(int i=0;i<11;i++)if(g[i]<0)++z[1],cap++,ic.emplace_back(1<<i,0);
"""+old[b:]
 old=old.replace('g[i]!=ax','true').replace('g[j]!=ax','true').replace('q[ax][g[i]][g[j]]','D[g[i]][g[j]]')
 a=old.index('out<<z[0]');b=old.index(' rows++;',a)
 old=old[:a]+"""int p=z[0],nc=z[2];if(cap<19||Cp(p,nc)<30-z[1]){scalar=true;break;}Ax A{p,nc,z[1],vector<vector<U>>(p,vector<U>(nc))},B{nc,p,z[1],vector<vector<U>>(nc,vector<U>(p))};int direct=0;
 for(int ii=0;ii<N;ii++){int e=orig[ii],cnt[3]{},v[3]{};for(int s=0;s<3;s++)for(int j=0;j<sidecap[s].size();j++)if(!(sidecap[s][j]&~e))cnt[s]++,v[s]=j;
 if(cnt[1]){assert(cnt[1]==1&&!cnt[0]&&!cnt[2]&&sidecap[1][v[1]]==e);direct++;}
 else{assert(cnt[0]==1&&cnt[2]==1&&(sidecap[0][v[0]]|sidecap[2][v[2]])==e);assert(!A.M[v[0]][v[2]]);A.M[v[0]][v[2]]=B.M[v[2]][v[0]]=1ull<<ii;}}
 assert(direct==z[1]);na++;separate(A,ALL,cut);separate(B,ALL,cut);
 }int state=0;if(!scalar){vector<Rule>r={{ALL,30,30},{SH,10,pc(SH)}};for(auto [u,b]:cut){r.push_back({u,0,b});if(30>b)r.push_back({ALL^u,30-b,pc(ALL^u)});}nodes=0;budget=5000;state=ind(0,0,ALL,r);}out<<ix<<" "<<state<<" "<<na<<" "<<cut.size()<<" "<<nodes<<" "<<scalar;if(!state&&!scalar){for(auto[u,b]:cut)out<<" "<<u<<" "<<b;}out<<"\\n";out.flush();
"""+old[b:]
 return old
def go(k,n):
 out=h/f'eight_lex_width11_{k}.dat';s=source()
 with tempfile.TemporaryDirectory()as td:
  t=Path(td);f=t/'a.cpp';e=t/'a';f.write_text(s);subprocess.run(['g++','-O3','-std=c++17',f,'-o',e],check=True);subprocess.run([e,h/'eight_sign_three.dat',h/'eight_raw_30.dat',h/'eight_provenance_30.dat',h/'eight_0705_remaining.dat',out,str(k),str(n)],check=True)
if __name__=='__main__':go(*map(int,sys.argv[1:]))
