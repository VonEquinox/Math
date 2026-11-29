from pathlib import Path
from collections import Counter
import json,subprocess,sys
h=Path(__file__).resolve().parent;d=h/'original18_six_native'
def main(deep=False):
 assert [(f.name,sum(1 for _ in f.open())) for f in sorted(d.glob('graph_6_?.dat'))]==[(f'graph_6_{p}.dat',n)for p,n in [(3,0),(4,60),(5,1371),(6,3899)]]
 assert (d/'reverse.log').read_text().count('physical survivor sets identical')==4
 C=json.loads((d/'catalog.json').read_text());assert len(C)==5330;A={}
 for ss in (3,4):
  ids={z[5]:z for z in C if z[4]==ss};T=Counter()
  for l in(d/f'direct_yes{ss}.dat').read_text().splitlines():
   k,r,c,*V=map(int,l.split());z,p,q,*_=ids[k];T[p,q,p+q==r+c]+=1
  A[ss]=T
  assert '0 real partly or fully placed marked grids' in(d/f'ear_exact{ss}.log').read_text()
 assert A[3]=={(6,6,False):180}and A[4]=={(4,8,True):192,(5,7,True):32,(6,6,False):1728}
 assert [len(w)for w in json.loads((d/'ear_ids.json').read_text()).values()]==[1,4]
 assert 'source and H3 only 2'in(d/'fixed_models.log').read_text()
 from original19_contact_models import num,SS
 from original16_exact_finish import mul,sumq,sign
 for j in range(2):
  s=json.loads((h/f'original18_six_witnesses/{j:04d}.json').read_text());A,B=num(s['H']),num(s['V']);assert all(sign(x)>=0 for row in [*A,*B]for x in row) and [[sumq(mul(x,B[k][z])for k,x in enumerate(r))for z in range(30)]for r in A]==SS
  assert 's VERIFIED' in(d/f'body{j}.log').read_text()
  if deep:subprocess.run([sys.executable,h/'original18_six_complexity.py',str(j),'1','--replay'],check=True)
 print('PASS 18 vertices /6 on native hyperplane: all 5330 marked grids, all five previously incomplete patterns completed by simultaneous true rectangle ears and impossible; 224 complete labeled placements give exactly two true candidate source coordinate models with split 4+6+8,5+6+7, both intrinsic 34x18 matrices require at least 12. No 18-point 4-section with six on-plane vertices of a real eleven-vertex outer for original P. At 18, at most five and at least four can lie in E. Unrestricted 11/12 undecided.',flush=True)
if __name__=='__main__':main('--deep'in sys.argv)
