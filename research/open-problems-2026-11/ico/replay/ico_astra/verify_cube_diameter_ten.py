from pathlib import Path
import os,sys,tempfile,subprocess,json
from collections import Counter
from fractions import Fraction as Q
h=Path(__file__).resolve().parent
def run(a,**kw):return subprocess.run(list(map(str,a)),cwd=h,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'),check=True,**kw)
def main():
 run([sys.executable,'two_collinearity_count.py']);run([sys.executable,'local_cube_antipodes.py']);run([sys.executable,'section_grid_data.py']);run([sys.executable,'gale_chords.py',30]);run([sys.executable,'anchored_cube_ten_audit.py','opposites'])
 with tempfile.TemporaryDirectory(prefix='cube_diameter_')as t:
  t=Path(t);st=t/'s';ev=t/'e';q=t/'p';q2=t/'q';run(['g++','-O3','-std=c++17','anchored_cube_ten.cpp','-o',q]);run([q,'/tmp/ico_opp30.dat',st,ev]);assert st.read_text()==(h/'cube_diameter_d10.dat').read_text()
  run(['g++','-O3','-std=c++17','cube_diameter_reverse.cpp','-o',q2]);run([q2,'/tmp/ico_opp30.dat',st])
  from positive_orbits import G
  from gamma_dd_census import catalog,audit
  from gamma_dd_weak import go
  a=t/'dd';run(['g++','-O3','-std=c++17','gamma_extreme_dd.cpp','-o',a]);run(['g++','-O3','-std=c++17','gamma_extreme_rank.cpp','-o','/tmp/ico_gam_dd_rank']);run(['g++','-O3','-std=c++17','gamma_quota_cover.cpp','-o','/tmp/ico_gquota'])
  C={tuple(map(int,x.split()))for x in st.read_text().splitlines()};stats=Counter()
  while C:
   d=min(C);orb={tuple(sorted(g[32+j]for j in d))for g in G};assert orb<=C;C-=orb;key='_'.join(map(str,d));X=json.loads((h/'gamma10_dd_certificates'/(key+'.json')).read_text())
   Y,N,_=catalog(d,a);Y2,N2,_=catalog(d,'/tmp/ico_gam_dd_rank');assert Y==Y2 and N==N2==X['rays']and len(Y)==X['rects'];qq=audit(Y,[(i,Q(w))for i,w in X['w']]);assert qq==Q(X['q'])
   if qq<=11:assert qq>10 and go(10,list(d),0,True)=='NONE';stats['integer']+=1
   else:stats['fractional']+=1
  assert stats=={'fractional':7,'integer':2}
 print('PASS exact unrestricted slack obstruction for all 225 physical anchored projective-cube plus axial diameter 10-sets. Every 6D outer P with at least eight projective quotient directions needs at least THREE distinct collinear projective triples; still no unconditional width-12 lower.',flush=True)
if __name__=='__main__':main()
