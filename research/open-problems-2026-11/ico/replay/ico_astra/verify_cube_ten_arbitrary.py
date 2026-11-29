"""Unrestricted width-eleven theorem: if all original failed balances are contained in a physical ten-set that includes eight projective cube vertices, impossible. Any two additional target vertices. Independent geometric orders and two exact extremal-ray catalogues."""
from verify_cube_diameter_ten import run,h
from anchored_cube_ten_audit import G,info,ref,catalog,audit,integer,Q
from itertools import combinations
from collections import Counter
from pathlib import Path
import sys,tempfile,json
def main():
 run([sys.executable,'section_grid_data.py']);run([sys.executable,'gale_chords.py',30]);run([sys.executable,'anchored_cube_ten_audit.py','opposites'])
 with tempfile.TemporaryDirectory(prefix='ico_cube10_any_')as q:
  t=Path(q)
  def exe(name,path=None):
   a=t/name if path is None else path;run(['g++','-O3','-std=c++17',name+'.cpp','-o',a]);return a
  run([exe('anchored_cube_ten'),'/tmp/ico_opp30.dat',t/'a',t/'examples']);C={tuple(sorted(map(int,l.split()[2:10])))for l in(t/'examples').read_text().splitlines()};assert C=={tuple(map(int,l.split()))for l in(h/'cube_physical_75.dat').read_text().splitlines()}and len(C)==75;run([exe('cube_unanchored_reverse'),'/tmp/ico_opp30.dat','cube_physical_75.dat'])
  ranks=exe('gamma_extreme_rank','/tmp/ico_gam_dd_rank');native=exe('gamma_extreme_dd');exe('gamma_quota_cover','/tmp/ico_gquota')
  D={tuple(sorted(c+b))for c in C for b in combinations(sorted(set(range(30))-set(c)),2)};assert len(D)==17325;S,B,A,K=info();N=Counter();Z=Counter();ids=0
  while D:
   d=min(D);orb={tuple(sorted(g[32+j] for j in d))for g in G};assert orb<=D;D-=orb;rk=len(ref([K[j]for j in d])[0]);col=any(len(ref([K[j]for j in d if j!=i])[0])<rk for i in d)
   if col:tag='coloop'
   else:
    Y1,r,_=catalog(d,native);Y2,r2,_=catalog(d,ranks);assert Y1==Y2 and r==r2;X=json.loads((h/'gamma10_dd_certificates'/('_'.join(map(str,d))+'.json')).read_text());assert X['rays']==r and X['rects']==len(Y1);score=audit(Y1,[(i,Q(w))for i,w in X['w']]);assert score==Q(X['q']);tag='strict'if score>11 else 'integer'
    if tag=='integer':assert score>10 and integer(10,list(d),0,True)=='NONE'
   N[tag]+=1;Z[tag]+=len(orb);ids+=1
   if ids%25==0:print('physical orbit',ids,'of 176',dict(N),flush=True)
  assert N=={'coloop':26,'strict':145,'integer':5}and Z['coloop']==2520 and Z['integer']==210 and sum(Z.values())==17325
 print('PASS ALL 17325 physical ten-sets extending one of the 75 projective cube eight-sets, no diameter restriction: 176 H3 orbits, 26 coloop +145 strict weighted +5 complete integer; physical counts',dict(Z),'. Therefore a width-eleven factorization of the original P with exactly ten genuine balance failures cannot have a projective cube amongst them. Dimension unrestricted.',flush=True)
if __name__=='__main__':main()
