"""Cold all-real radius-k local geometry: check the full S7 orbit and the unconstrained extension-space search, plus piecewise actual witnesses as needed."""
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
import json,sys,subprocess
P=Path(__file__).resolve().parent;J=json.loads((P.parent/'astra_cube6/small/upper-7-18-affine.json').read_text())['hyperplanes'];v=[(1,*r['a'],2-sum(r['a']))for r in J];origin=Counter(v)
def main(w,k):
 w=Path(w);w.mkdir(parents=True,exist_ok=True);exe=w/'tree';subprocess.run(['c++','-std=c++17','-O3',P/'seven19_real_localspace.cpp','-o',exe],check=True);(w/'base').write_text('\n'.join(' '.join(map(str,r[1:]))for r in v));com=list(combinations(range(18),k));(w/'jobs').write_text('\n'.join(' '.join(map(str,t))for t in com))
 runargs=[(0,0)] if k<=4 else [(80000,0),(600000,9392),(3000000,4510)];got=set();left=com;ns=[]
 for j,(cap,seed) in enumerate(runargs):
  if not left:break
  (w/'jobs').write_text('\n'.join(' '.join(map(str,t))for t in left));ap=w/f'answers{j}';lp=w/f'log{j}'
  with ap.open('w')as a,lp.open('w')as b:subprocess.run([exe,P.parent/'astra_cube6/small/classes.txt',w/'base',w/'jobs',str(k),str(cap)]+([str(seed)]if seed else []),stdout=a,stderr=b,check=True)
  ls=lp.read_text().splitlines();assert len(ls)==len(left)+1 and all((('status OPEN'in l)^('status complete'in l)) for l in ls[:-1])
  left=[tuple(map(int,l.split()[1:1+k]))for l in ls[:-1]if 'status OPEN'in l];ns.append(ls[-1]);print('pass',j,'open',len(left),ls[-1],flush=True)
  for l in ap.read_text().splitlines():
   u=tuple(map(int,l.split()));assert len(u)==144;got.add(tuple(sorted(u[i:i+8]for i in range(0,144,8))))
 assert not left
 full={tuple(sorted((r[0],)+tuple(r[1+i]for i in p)for r in v))for p in permutations(range(7))};assert len(full)==2520;theory={a for a in full if 18-sum((Counter(a)&origin).values())<=k};print(ls[-1],len(theory),'in known orbit',len(got-theory),'new',flush=True)
 assert got==theory and ((k not in(2,3,4,5))or len(got)=={2:1,3:2,4:5,5:7}[k])
if __name__=='__main__':main(sys.argv[1],int(sys.argv[2]))
