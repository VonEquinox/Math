"""Independent enumerator of inclusion-minimal SIX-constraint covers: take a canonical subset of true double sources, then branch on entire unary bundles for a direction. Charge zero if omitting any of the six true contractions eliminates demand. Compile a parametrized copy without changing five-cut proof sources. Integer-only, no external solver."""
from pathlib import Path
import subprocess,sys
P=Path(__file__).resolve().parent
def compile0(folder):
 p=Path(folder);p.mkdir(exist_ok=True,parents=True);s=(P/'seven19_bundle_exact.cpp').read_text();u=(P/'seven19_bundle_csp.hpp').read_text()
 s=s.replace('array<int,5>','array<int,6>').replace('sing[5]','sing[6]').replace('e<5','e<6').replace('i<=5','i<=6').replace('array<Bundle,5>','array<Bundle,6>').replace('K=14-L','K=13-L').replace('<15-K','<12-K').replace('for(int m=1;','for(int m=0;').replace('max(0,3-d[e])','max(0,2-d[e])').replace('&&d[e]<=3','&&d[e]<=2')
 u=u.replace('array<Dom,5>','array<Dom,6>').replace('array<Table,5>','array<Table,6>').replace('R mins[5]','R mins[6]')
 # Optional exact leaf records chosen independently in the bundle domain search, for crosschecking full restricted-orbit catalogues rather than only their count.
 s=s.replace('vector<int>chosen;','vector<int>chosen; std::ofstream physicaldump;')
 s=s.replace('int G;ifstream f(d+', 'if(const char*t=getenv("EULER_BUNDLE_DUMP"))physicaldump.open(t);int G;ifstream f(d+')
 u=u.replace('if(at<0){hits++;return;}', 'if(at<0){hits++;if(physicaldump.is_open()){vector<int> v=chosen;for(int i=0;i<ng;i++){auto &a=ds[i];int w=0;while(!a.a[w])w++;int j=w*64+__builtin_ctzll(a.a[w]);for(int id:bb[order[i]].b[j].ids)if(id>=0)v.push_back(id);}sort(v.begin(),v.end());for(int id:v)physicaldump<<id<<" ";physicaldump<<"\\n";}return;}')
 (p/'six-bundle.cpp').write_text(s);(p/'seven19_bundle_csp.hpp').write_text(u)
 subprocess.run(['c++','-O2','-std=c++17','-march=native','-I'+str(P),p/'six-bundle.cpp','-o',p/'bundle'],check=True)
if __name__=='__main__':compile0(sys.argv[1])
