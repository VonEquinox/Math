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
  C,R=w;i=R[0][0];S=h/'polar_b19_slope_status';s=json.loads((S/f'{i}.json').read_text());q=sum(n for j,n in R);assert s['ids']==[j for j,n in R]and s['orbit']==q
  if s['status']!='NONE':return s['status'],q
  F,v=cnf(C,19);t=f'p cnf {v} {len(F)}\n'+''.join(' '.join(map(str,l))+' 0\n'for l in F);assert hashlib.sha256(t.encode()).hexdigest()==s['hash']
  with tempfile.TemporaryDirectory(prefix='b19replay')as tmp:
   d=Path(tmp);f=d/'c';p=d/'p';f.write_text(t);p.write_bytes(gzip.decompress((S/f'{i}.gz').read_bytes()));out=run(['/tmp/ico_drattrim',f,p],capture_output=True,text=True).stdout;assert 's VERIFIED'in out
  return 'NONE',q
 with ThreadPoolExecutor(max_workers=4)as pool:R=list(pool.map(chk,G.items()))
 c=Counter();ns=Counter()
 for k,n in R:c[k]+=n;ns[k]+=1
 assert c=={'NONE':15459,'OPEN':615,'FOUND':31};print('PASS rebuilt exact signed-cluster CNF and DRAT proofs for all physical excluded directions (counts and distinct CNFs)',dict(c),dict(ns),flush=True)
 run([sys.executable,'polar_b19_geometry.py']);run([sys.executable,'polar_b19_bad_point_exact.py']);A=json.loads((h/'polar_b19_collision127.json').read_text());assert A['survive']==0 and A['span_count']==11 and len(A['lines'])==8
 run([sys.executable,'verify_polar_threelevel_pencils.py']);print('PASS every actual completely balanced factorization with rank<=5 of width <=19 and nontrivial slope must have a two-level real physical cut. No supposition xc>=12, no timeout used.',flush=True)
if __name__=='__main__':main()
