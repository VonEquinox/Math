"""Regenerate from all 648 complete physical faces the budget-b signed compatibility CNFs (costs quantifying actual columns) at p=11; check every archived noncut proof separately, with only exact identical input lists merged. For b17 all 304 noncut orbits are refuted. Optional --fresh rebuilds face projection catalogues. Only actual rank-five model and small bounded-lift assumptions are made."""
from polar_b17_slope_sat import cnf
from verify_polar_rankone_six import run,h
from polar_balanced16_directions import main as exact_cut_lift
from polar_cutgraph_budget import budget,target as endpoint_matrix
from polar_w16_targets import *
from concurrent.futures import ThreadPoolExecutor
import os
def slopes(b):
 D=json.loads((h/'polar_balanced_equivariant_p11r4.json').read_text());G={}
 for i,n,C in D['orbits']:
  if i not in (0,1,12):G.setdefault(tuple(C),[]).append((i,n))
 def work(x):
  C,rr=x;z=rr[0][0];sd=h/f'polar_b{b}_slope_status';ff=sd/f'{z}.gz';mf=sd/f'{z}.json';p=json.loads(mf.read_text());assert p['status']=='NONE'and p['ids']==[i for i,n in rr];F,vc=cnf(C,b);so=f'p cnf {vc} {len(F)}\n'+''.join(' '.join(map(str,q))+' 0\n'for q in F);assert hashlib.sha256(so.encode()).hexdigest()==p['hash']
  with tempfile.TemporaryDirectory(prefix='ico_b17dirre')as d:
   t=Path(d);f=t/'c';pr=t/'p';f.write_text(so);pr.write_bytes(gzip.decompress(ff.read_bytes()));a=run(['/tmp/ico_drattrim',f,pr],capture_output=True,text=True).stdout;assert 's VERIFIED'in a
  return len(rr),sum(n for i,n in rr)
 with ThreadPoolExecutor(max_workers=4)as pool:Z=list(pool.map(work,G.items()))
 assert tuple(map(sum,zip(*Z)))==(304,16074);print('PASS regenerated independent exact signed-complete-cluster SAT and archived DRAT on',len(G),'distinct literal formulas,',304,'physical orbit rows, all',16074,'non-cut modular projective possibilities.',flush=True)
def end(k,r):
 B=endpoint_matrix(k,r);db=h/'polar_cut_endpoint_drat';pp=db/(f'{k}_{r}.json');p=json.loads(pp.read_text());z=db/f'{k}_{r}.gz';A=p['anc'];assert p['code']==20 and p['widthlen']==len(B[0])and all(B[i][j]!=O for i,j in A)and all(B[i][y]==O or B[x][j]==O for(i,j),(x,y)in combinations(A,2))
 with tempfile.TemporaryDirectory(prefix='ico_b17endre')as d:
  t=Path(d);f=t/'c';pr=t/'p';encode(B,11,f,A,True,True,False);assert hashlib.sha256(f.read_bytes()).hexdigest()==p['h'];pr.write_bytes(gzip.decompress(z.read_bytes()));a=run(['/tmp/ico_drattrim',f,pr],capture_output=True,text=True).stdout;assert 's VERIFIED'in a
 print('PASS real cut',k,'missing-endpoint maximal envelope',r,'all unrestricted eleven common outside-label NMF ruled out.',flush=True)
def main():
 os.chdir(h);b=17
 if '--fresh'in sys.argv:run([sys.executable,'polar_balanced_equivariant_lines.py',11,4])
 slopes(b);exact_cut_lift();C=[]
 for k in (2,3):
  cases,mx=budget(k,b,True);C+=[(k,r)for r,n,c in mx]
 assert C==[(2,32),(2,16384),(3,1),(3,16384)]
 if '--slopes-only'in sys.argv:return
 # Old physical 30x16 certified all R subset of singleton degree-two on the 3+3 graph, including R empty.
 from verify_polar_balanced16_outer import check as oldcheck
 from polar_b17_last_intrinsic import get
 # For the remaining single degree-three removed R, 14 multi-target endpoints + its three incident single-target labels exhaust width 17; all actual vertices lie in the canonical mother cone. Its 31 facets are valid on T, with Farkas extension to the outer. The 3 physical target columns remain mandatory.
 assert len(get(17))==31 and len(get(17)[0])==17
 def verify_case(z):
  if z==(3,16384):return oldcheck(3)
  if z==(3,1):
   run([sys.executable,'polar_b17_last_joint.py',1,'--replay'])
   return run([sys.executable,'polar_b17_last_joint.py',0,'--replay'])
  return end(*z)
 with ThreadPoolExecutor(max_workers=4)as pool:list(pool.map(verify_case,C))
 print('PASS every polar 6D eleven-vertex outer of true total residual rank two has at least EIGHTEEN vertices in its completely balanced 4D common-kernel slice. Does not assert unrestricted xc>=12.',flush=True)
if __name__=='__main__':main()
