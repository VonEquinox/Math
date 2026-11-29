"""Make a chart-agnostic binary-integrality checker from the independent integer-bounds (HiGHS suggestions only) search. No assumptions on shape symmetry or grouping."""
from pathlib import Path
p=Path(__file__).resolve().parent;o=p.parents[3]/'small/orbit_solver.cpp';s=o.read_text();a=s.index(' Case(const vector<vector<int>>&groups');b=s.index('  R=rows.size();',a);s=s[:a]+''' Case(istream&f, long long lim){
  limit=lim;int rr;f>>n>>h>>rr;assert(n>0 && h>0);for(int i=0;i<n;i++)ids.push_back(i);S=1;grp.assign(n,0);std::vector<int>need{h};T=64;
  for(int t=0;t<rr;t++){int a,b,k;f>>a>>b>>k;vector<int>v(k);for(int&j:v){f>>j;assert(0<=j&&j<n);}add(v,a,b);}
'''+s[b:]
s=s[:s.index('int main(int ac,char**av)')]+'''int main(int ac,char**av){
 ifstream f(av[1]);Case c(f,atoll(av[2]));assert(f);c.dfs(c.initialL,c.initialU,c.LL,c.UU,0);cout<<"SOURCE DFS exact nodes "<<c.nodes<<" duals "<<c.duals<<" gf "<<c.gf<<" complete "<<(!c.incomplete)<<" YES "<<c.positive<<endl;if(c.positive){cout<<"WITNESS";for(int x:c.wit)cout<<" "<<x;cout<<endl;}
}''';(p/'branch.cpp').write_text(s)
