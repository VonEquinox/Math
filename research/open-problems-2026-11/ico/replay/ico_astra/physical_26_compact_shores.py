"""For c=26 the only unmet decision on the entire sorted lower Pareto strip is p=4,q in {11,12}. For budget4+11 (15 off sources) <=3 true failures impossible since adjoining four native points gives <=19 vertices. Four-defect locus covered by the unconditional total excess10 family: the four-side ALONE needs 26-4*3=14 units. Recompute all retained REAL cells, pencils, planes with shore-specific threshold; treat lower-defect heights as witnesses if any. Also tests 4x12, where lower-defect charts separately matter if no construction."""
import original18_four_real_slopes as r,inspect,re
from original18_four_real_slopes import *
def go():
 out=h/'physical26_compact_shores';out.mkdir(exist_ok=True)
 co=inspect.getsource(compile1).replace('id[0]+id[1]<=14','id[0]<=4&&id[1]<=12');ns={};exec(co,r.__dict__,ns)
 sr=inspect.getsource(one);a=sr.index('assert all(sumq');b=sr.index('found[(p,q',a);sr=sr[:a]+sr[b:];sr=sr.replace("f.parent/(m+'_real.json')","outdir/(m+'_real.json')");n1={};exec(sr,dict(r.__dict__,outdir=out),n1)
 with TemporaryDirectory()as tmp:
  t=Path(tmp);Ex={k:ns['compile1'](k,t)for k in [4,5]};pl=t/'p';subprocess.run(['g++','-O3','-std=c++20','-fsanitize=signed-integer-overflow','-fno-sanitize-recover=all',h/'nearfull_grid_extremal_planes.cpp','-o',pl],check=True)
  for f in sorted((h/'original18_fourdef').glob('*_flats.json')):n1['one'](f,Ex,pl)
if __name__=='__main__':go()
