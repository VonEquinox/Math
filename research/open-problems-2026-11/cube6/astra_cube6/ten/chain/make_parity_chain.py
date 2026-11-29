"""Build an optional exact refinement that enforces the proved 42 support caps.
Usage: python make_parity_chain.py OUTPUT.cpp; then c++ -O3 -std=c++17 OUTPUT.cpp -o solver.
The input geometry/demand file has exactly the format expected by chain.cpp.
"""
import sys
from pathlib import Path
p=Path(__file__).resolve().parent
s=(p/"chain.cpp").read_text()
def sub(a,b):
    global s
    assert s.count(a)==1,a
    s=s.replace(a,b)
sub("struct Bin{vector<int>atoms,child;","struct Bin{int parityGroup=-1;vector<int>atoms,child;")
sub("struct Lvl{vector<Bin>b;","struct Lvl{vector<int> parityCap;vector<Bin>b;")
sub("struct Act{vector<unsigned char>q;","struct Act{vector<pair<int,int>> par;vector<unsigned char>q;")
sub("long long limit,vis=0,writes=0,baseN=0;","long long limit,vis=0,writes=0,baseN=0,parStopped=0;")
sub("  for(auto&b:o.b){U a=A[b.atoms[0]].h;", """  map<set<int>,int> PG; set<int>coveredG;
  for(auto&b:o.b){set<int>gg;
   for(int id:b.atoms){int gm=0;for(int t=0;t<7;t++)if(A[id].a[t]%2)gm|=1<<t;assert(pc(gm)==4||pc(gm)==6);gg.insert(gm);}
   if(!PG.count(gg)){int j=PG.size();PG[gg]=j;o.parityCap.push_back(2*gg.size());
    for(int gm:gg)assert(coveredG.insert(gm).second);}
   b.parityGroup=PG[gg];
  }
  assert(coveredG.size()==42);
  for(auto&b:o.b){U a=A[b.atoms[0]].h;""")
sub("op.q[j]=n;op.qv.assign", """op.q[j]=n;op.par.clear();
    for(int a=0;a<ids.size();a++)if(op.q[a]){int z=L[l+1].b[ids[a]].parityGroup,q0=op.q[a];
     auto jt=find_if(op.par.begin(),op.par.end(),[z](auto v){return v.first==z;});
     if(jt==op.par.end())op.par.emplace_back(z,q0);else jt->second+=q0;
    }
    for(auto [z,ng]:op.par)if(ng>L[l+1].parityCap[z])return;
    op.qv.assign""")
sub("int force[63]={},avail[63]={};for(auto[j,n]:sel){auto&b=o.b[j];",
    "int force[63]={},avail[63]={},par[64]={};for(auto[j,n]:sel){auto&b=o.b[j];int z=b.parityGroup;par[z]+=n;if(par[z]>o.parityCap[z]){parStopped++;return false;}")
sub("vector<int>v(n);Nec below;","vector<int>v(n);int usage[64]={};Nec below;")
sub("checks[l]++;int sz=below.size();","""checks[l]++;bool feasible=true;
    for(auto [v,nv]:op.par)if(usage[v]+nv>nx.parityCap[v])feasible=false;
    if(!feasible){parStopped++;continue;}
    for(auto [v,nv]:op.par)usage[v]+=nv;
    int sz=below.size();""")
sub("below.resize(sz);if(win||partial)return;","below.resize(sz);for(auto [v,nv]:op.par)usage[v]-=nv;if(win||partial)return;")
sub("f>>g>>p>>h>>N;order.resize(7);","f>>g>>p>>h>>N;assert(p>=10&&p<=13);order.resize(7);")
sub('cout<<" cap-open "<<partial', 'cout<<" parity-cap-prunes "<<parStopped<<" cap-open "<<partial')
Path(sys.argv[1]).write_text(s)
