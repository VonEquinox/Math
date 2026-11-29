"""Verify the 63 conically separated H3 orbits for the two (2 by 2) projected failure-quadrilaterals and one light antipodal pair needed by three independent genuine carrier normals in the 2+4+4 case."""
from verify_cube_diameter_ten import run,h
from anchored_cube_ten_audit import G,info,ref,catalog,audit,integer,Q
from pathlib import Path
from collections import Counter
import sys,tempfile,json
def main():
 run([sys.executable,'section_grid_data.py']);run([sys.executable,'gale_chords.py',30]);run([sys.executable,'seven_joint_stress_data.py']);run([sys.executable,'double_quad_ten_targets.py'])
 with tempfile.TemporaryDirectory(prefix='quad10cert_')as tmp:
  t=Path(tmp)
  def ex(a,p=None):
   path=t/a if p is None else p;run(['g++','-O3','-std=c++17',a+'.cpp','-o',path]);return path
  native=ex('gamma_extreme_dd');rank=ex('gamma_extreme_rank','/tmp/ico_gam_dd_rank');ex('gamma_quota_cover','/tmp/ico_gquota');Z=Counter();P=Counter()
  for l in(h/'double_quad_ten_orbits.dat').read_text().splitlines():
   i,s,marked,*d=map(int,l.split())
   if not marked:continue
   Y,N,_=catalog(d,native);Y2,n2,_=catalog(d,rank);assert Y==Y2 and N==n2;X=json.loads((h/'gamma10_dd_certificates'/('_'.join(map(str,d))+'.json')).read_text());assert X['rays']==N and X['rects']==len(Y);q=audit(Y,[(v,Q(w))for v,w in X['w']]);assert q==Q(X['q']);tag='weight'if q>11 else 'integer'
   if tag=='integer':assert q>10 and integer(10,d,0,True)=='NONE'
   Z[tag]+=1;P[tag]+=s
   if i%10==0:print('physical orbit',i,'of 63',dict(Z),flush=True)
  assert Z=={'weight':48,'integer':15}and sum(P.values())==3081
  print('PASS all 3081 physical ten-failure sets with two disjoint stress-cyclic coplanar quadrilaterals sharing an external edge-fiber pencil, plus an antipodal diameter through an applicable shared or transverse pencil: 63 H3 orbits; 48 strict exact weights, 15 complete integers.',dict(P),flush=True)
if __name__=='__main__':main()
