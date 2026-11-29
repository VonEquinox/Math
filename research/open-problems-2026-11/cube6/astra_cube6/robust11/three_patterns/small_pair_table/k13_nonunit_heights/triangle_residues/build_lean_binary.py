"""Generate the elementary native inverse tower, deliberately independent of ternary pair-prices, dense quotient tables and all hash-based physical pruning."""
from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;dst=Path(sys.argv[1]);src=Path(sys.argv[2])if len(sys.argv)>2 else Path('/tmp/euler-binary-signed.cpp')
s=src.read_text();main=s[s.index('int main(int ac,char**av)'):]
A=s[:s.index('const int M=14348907;')]
A='// CORE uses only elementary graph margins, exact nonnegative integer enumeration, actual 128 native evaluations.\n#include <unordered_map>\n'+A
A+=r'''
int ff[35][4],TT[35],check[15][35];I7 dT{};I21 coT{};I35 W0{},Rem{};vector<int>zz;vector<pair<int,int>>atom;vector<int>arow[7][35];bool plantMode=false;L oriented=0,validX=0;
int code(I35 const&a){for(auto&w:check){int v=0;for(int t=0;t<35;t++)v+=w[t]*a[t];if(v%3)return 1;}return 0;}
namespace Joint{I7 Di[462];I21 F[462];}
namespace Quota{I7 U[462];}
void leanprep(){std::map<int,int> ix;int ny[35]{};for(int t=0;t<35;t++){int m=0;for(int i:tc[t])m|=1<<i;ix[m]=t;}
 for(int r=0;r<462;r++){int f=rr[r].type,v=0;for(int i=0;i<7;i++)if(f==5?rr[r].c[i]==0:rr[r].c[i]<=0)v|=1<<i;if(f==5){int t=ix.at(v);ff[t][ny[t]++]=r;}if(f==3||f==4)arow[f][ix.at(v)].push_back(r);for(int t=0;t<35;t++)if(rr[r].T[t]){for(int i:tc[t])Joint::Di[r][i]++;for(int e:te[t])Joint::F[r][e]++;}for(int i=0;i<7;i++)Quota::U[r][i]=2*rr[r].S[i]-Joint::Di[r][i];for(int e=0;e<21;e++)Joint::F[r][e]-=Joint::Di[r][edgeP[e][0]]+Joint::Di[r][edgeP[e][1]];}for(int n:ny)assert(n==4);}
'''
A+=s[s.index('bool recover()'):s.index('vector<pair<int,int>> atom;')]
port=(p/'port_join.hpp').read_text();port=port[:port.index('long long trial=')]+'}\n';port=port.replace('m^Quota::phase[ty][r]','m');A+=port
d=s[s.index('namespace DI{'):s.index('void chooseD(int lo,int n,vector<int>const&G)')]
d=d.replace('PJoint::actualdeg=oi;static const vector<int>X;if(!Tight41::test(rrD,E,exrows))return;','')
assert 'PJoint'not in d and 'Tight41'not in d
A+='namespace FastOwner{\n'+d+'}\n'
sfr=(p/'signed_potential_front.hpp').read_text().replace('PJoint::initPrice(W0,k);','');A+=sfr
i=main.index('pre("');j=main.index('SFront::preG();');main=main[:i]+r'''leanprep();preSwap();{ifstream z("'''+str(p.parent/'native_layers/ternary_parity.txt')+r'''");for(auto&a:check)for(int&v:a)assert(z>>v);}'''+main[j:]
A+=main
q=dst.with_suffix('.cpp');q.write_text(A);subprocess.run(['g++','-std=c++17','-O1','-g0','-mpopcnt','--param','ggc-min-expand=12','--param','ggc-min-heapsize=4096',str(q),'-o',str(dst)],check=True)
