"""Budget19 rigorous modular signed-cluster certificates plus exact lift of all 646 overtly admitted directions, including the bad-prime collision. Equivalent whether original coefficients are real, algebraic or rational."""
from verify_polar_rankone_six import h,run
from polar_b17_slope_sat import cnf
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
import tempfile,gzip,json,hashlib,sys,os
def main():
 os.chdir(h);G={};X=json.loads((h/'polar_balanced_equivariant_p11r4.json').read_text())
 if '--fresh'in sys.argv:run([sys.executable,'polar_balanced_equivariant_lines.py',11,4]);assert json.loads((h/'polar_balanced_equivariant_p11r4.json').read_text())==X
 for i,o,c in X['orbits']:G.setdefault(tuple(c),[]).append((i,o))
 assert len(G)==105 and sum(q for R in G.values()for i,q in R)==16105
 def chk(w):
  C,R=w;i=R[0][0];S=h/'polar_b20_slope_status';s=json.loads((S/f'{i}.json').read_text());q=sum(n for j,n in R);assert s['ids']==[j for j,n in R]and s['orbit']==q
  if s['status']!='NONE':return s['status'],q
  F,v=cnf(C,20);t=f'p cnf {v} {len(F)}\n'+''.join(' '.join(map(str,l))+' 0\n'for l in F);assert hashlib.sha256(t.encode()).hexdigest()==s['hash']
  with tempfile.TemporaryDirectory(prefix='b19replay')as tmp:
   d=Path(tmp);f=d/'c';p=d/'p';f.write_text(t);p.write_bytes(gzip.decompress((S/f'{i}.gz').read_bytes()));out=run(['/tmp/ico_drattrim',f,p],capture_output=True,text=True).stdout;assert 's VERIFIED'in out
  return 'NONE',q
 with ThreadPoolExecutor(max_workers=4)as pool:R=list(pool.map(chk,G.items()))
 c=Counter();ns=Counter()
 for k,n in R:c[k]+=n;ns[k]+=1
 assert c=={'NONE':13554,'OPEN':2166,'FOUND':385};print('PASS rebuilt exact signed-cluster CNF and DRAT proofs for all physical excluded directions (counts and distinct CNFs)',dict(c),dict(ns),flush=True)
 run(['g++','-std=c++17','-O3','polar_b20_geometry_lines.cpp','-o','/tmp/ico_polar20_lines']);run([sys.executable,'polar_b20_geometry.py']);Y=json.loads((h/'polar_b20_lift_stage.json').read_text());assert sum(n for T,n,C,k,lv in Y['plane'])==20 and all(k==3 and lv<=4 for T,n,C,k,lv in Y['plane']);assert sum(n for T,n,C,k,lv in Y['line'])==2630 and all(k>=2 and (k>2 or lv<=4) for T,n,C,k,lv in Y['line'])
 bad=[i for i,n,k,lv,C in Y['point'] if k==0];assert bad==[127,145,160] and all(k!=1 or lv<=4 for i,n,k,lv,C in Y['point'])
 for i in bad:
  run([sys.executable,'polar_b20_bad_point_exact.py',i]);assert json.loads((h/f'polar_b20_collision{i}.json').read_text())['survive']==0
 print('PASS ALL real five- and six-level slopes have completely balanced height-width at least twenty-one (rank-five span); no guess about bounded denominators or lifting a modular coordinate point.',flush=True)
if __name__=='__main__':main()
