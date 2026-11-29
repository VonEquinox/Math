"""Fully independent seven-direction complete-bundle decomposition. The proof-only control may save all surviving original physical source keys for independent orbit cross-binding. Each direction now only needs one new cut, total free originals originally twelve."""
from pathlib import Path
import subprocess,sys
P=Path(__file__).resolve().parent
def go(dst):
 p=Path(dst);p.mkdir(parents=True,exist_ok=True);s=(P/'seven19_bundle_exact.cpp').read_text();t=(P/'seven19_bundle_csp.hpp').read_text()
 for a,b in [('array<int,5>','array<int,7>'),('sing[5]','sing[7]'),('e<5','e<7'),('i<=5','i<=7'),('nodes[7]','nodes[8]'),('array<Bundle,5>','array<Bundle,7>'),('K=14-L','K=12-L'),('<15-K','<7-K'),('for(int m=1;','for(int m=0;'),('max(0,3-d[e])','max(0,1-d[e])'),('&&d[e]<=3','&&d[e]<=1')]:
  assert a in s;s=s.replace(a,b)
 s=s.replace('vector<int>chosen;','vector<int>chosen;ofstream full_sol;').replace('int G;ifstream f(d+', 'if(const char*x=getenv("EULER_BUNDLE_DUMP"))full_sol.open(x);int G;ifstream f(d+')
 t=t.replace('array<Dom,5>','array<Dom,7>').replace('array<Table,5>','array<Table,7>').replace('R mins[5]','R mins[7]').replace('if(at<0){hits++;return;}','if(at<0){hits++;if(full_sol.is_open()){auto chosen_all=chosen;for(int i=0;i<ng;i++){auto &bm=ds[i].a;int w=0;while(!bm[w])w++;for(int j:bb[order[i]].b[w*64+__builtin_ctzll(bm[w])].ids)if(j>=0)chosen_all.push_back(j);}sort(chosen_all.begin(),chosen_all.end());for(int b:chosen_all)full_sol<<b<<" ";full_sol<<"\\n";}return;}');(p/'solver.cpp').write_text(s);(p/'seven19_bundle_csp.hpp').write_text(t);subprocess.run(['c++','-std=c++17','-O2','-march=native','-I'+str(P),p/'solver.cpp','-o',p/'bundle'],check=True)
if __name__=='__main__':go(sys.argv[1])
