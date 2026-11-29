"""Find the exact Pareto pairs (row sources, column sources) giving ALL native vertices with every cross in P. Nonaffine fully covered facetwise minima are balanced; for every nonzero balanced chart count separately both endpoint families, not the combined component-width objective which permits native direct slots."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess,sys
h=Path(__file__).resolve().parent
def run():
 with TemporaryDirectory(prefix='ico-pq')as name:
  t=Path(name);s=(h/'original_balanced_all_real.cpp').read_text().replace('V30 slack[30];','V30 slack[30];map<pair<int,int>,long long>counts;').replace(' int a[64],n[64]={}', ' {int x=ids[0].size(),y=ids[1].size();if(x>y)swap(x,y);counts[{x,y}]++;}\n int a[64],n[64]={}').replace('<<minw<<endl;','<<minw<<endl;for(auto [z,a]:counts)cout<<"PAIR "<<z.first<<" "<<z.second<<" "<<a<<endl;');assert s.count('counts[{x,y}]')==1
  x=(h/'original_balanced_crosscheck.cpp').read_text().replace('int ord0;','map<pair<int,int>,long long>counts;int ord0;').replace(' set<pair<int,int>>uniq;',' {int x=id[0].size(),y=id[1].size();if(x>y)swap(x,y);counts[{x,y}]++;}\n set<pair<int,int>>uniq;').replace('cout<<endl;\n}', 'cout<<endl;for(auto [z,a]:counts)cout<<"PAIR "<<z.first<<" "<<z.second<<" "<<a<<endl;\n}');assert x.count('counts[{x,y}]')==1
  total=set()
  for j,y in enumerate([s,x]):
   src=t/f'{j}.cpp';exe=t/f'{j}';src.write_text(y);subprocess.run(['g++','-O3','-std=c++20','-I',h,'-fsanitize=signed-integer-overflow','-fno-sanitize-recover=all',src,'-o',exe],check=True);allx=set()
   for i in range(4):
    with(h/f'original_balanced_all_data_{i}.dat').open('rb')as f:
     r=subprocess.run([exe,*([h/'original_balanced_all_slacks.dat']if j==0 else [])],stdin=f,capture_output=True,check=True,text=True).stdout
    pts={tuple(map(int,l.split()[1:3]))for l in r.splitlines()if l.startswith('PAIR ')};assert pts;allx|=pts;print('exact full slope method/chart',j,i,'distinct ordered-up-to-shore-exchange pairs',sorted(pts),flush=True)
   if j==0:total=allx
   else:assert allx==total
 T=total|{(1,30)};P={v for v in T if not any(u!=v and u[0]<=v[0]and u[1]<=v[1]for u in T)};print('PASS all real simultaneous true native crossing p,q frontier, includes rank-four affine regime, all pairs',sorted(T),'Pareto',sorted(P),flush=True);return T,P
if __name__=='__main__':run()
