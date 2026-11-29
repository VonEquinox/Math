from pathlib import Path
from itertools import combinations, permutations
from collections import Counter
import json,sys,subprocess,os
P=Path(__file__).resolve().parent;cy=tuple(tuple(sorted((j,(j+1)%6)))for j in range(6));G=[p for p in permutations(range(6))if{tuple(sorted((p[i],p[j])))for i,j in cy}==set(cy)]
def reps():
 R={}
 for r in range(1,7):
  for s in combinations(cy,r):
   key=min(tuple(sorted(tuple(sorted((p[i],p[j])))for i,j in s))for p in G);R[key]=s
 return sorted(R,key=lambda z:(len(z),z))
if __name__=='__main__':
 dr=Path(sys.argv[1]).resolve();dr.mkdir(exist_ok=True,parents=True);sec=float(sys.argv[2]);print('graphs',len(reps()),flush=True)
 for no,s in enumerate(reps()):
  code=','.join(''.join(map(str,e))for e in s);dd=dr/f'r{no}';lf=dr/f'r{no}.log';args=[sys.executable,P/'five17_cycle_typed.py',code,dd,str(sec)]
  with lf.open('a')as fp:q=subprocess.run(args,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'),stdout=fp,stderr=fp)
  st=Counter(json.loads(f.read_text())['st']for f in dd.glob('case*.json'));print(no,code,dict(st),flush=True)
  if st['yes']:break
