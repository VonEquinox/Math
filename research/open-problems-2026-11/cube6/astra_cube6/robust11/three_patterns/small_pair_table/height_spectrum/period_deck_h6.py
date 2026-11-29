from pathlib import Path
from itertools import permutations,combinations
from collections import Counter
from scipy.optimize import milp,Bounds,LinearConstraint
import numpy as np,json,sys,warnings,random
warnings.filterwarnings('ignore');p=Path(__file__).resolve().parent;C=[]
def rec(i,n,u):
 if i==6:C.append(tuple([1-v for v in u]+[1-n]));return
 for k in range(n+1):rec(i+1,n-k,u+[k])
rec(0,5,[]);ind={c:i for i,c in enumerate(C)};W=np.array([[int(sum(c[j]for j in range(7)if m>>j&1)==1)for c in C]for m in range(128)],np.int16)
raw=Path(sys.argv[1]);caps=float(sys.argv[2])if len(sys.argv)>2 else 3;G=tuple((0,1,*g) for g in permutations(range(2,7)))+tuple((1,0,*g)for g in permutations(range(2,7)))
blocks=[list(map(int,l.split()[1:]))for l in raw.read_text().splitlines()];ext=json.loads((p.parents[1]/'positive_real_spectrum/free-k20-m49.json').read_text());blocks +=[[ind[tuple(c)]for d,c in ext['planes']]]
V=[i for i in range(1,128)if i.bit_count()<=3];seed=4211;use=[]
for i,d in enumerate(blocks):
 assert len(d)==49 and all(W[s,d].sum()==20 for s in V)
 for a,b in ([(0,j)for j in (1,2,3)]if i<len(blocks)-1 else list(combinations(range(7),2))):
  g=(a,b,*[j for j in range(7)if j not in(a,b)]);x=[ind[tuple(C[u][j]for j in g)]for u in d];code=min(tuple(sorted(ind[tuple(C[u][j]for j in h)]for u in x))for h in G)
  if code not in use:use.append(code)
print('marked distinct period templates',len(use),flush=True);random.Random(seed).shuffle(use)
for i,x in enumerate(use):
 cnt=Counter(x);ix=list(cnt);M=W[V][:,ix];m=np.array(list(cnt.values()));q=V.index(3);U=np.array([14 if v==3 else 7 for v in V]);a=milp(np.ones(len(ix))*0,integrality=np.ones(len(ix)),bounds=Bounds(0,m),constraints=LinearConstraint(np.vstack((np.ones(len(ix)),M)),[17]+[-np.inf]*len(V),[17]+list(U)),options={'threads':1,'time_limit':caps,'mip_rel_gap':1,'mip_heuristic_effort':.5})
 if a.x is not None:
  y=np.rint(a.x).astype(int);K=[j for j,t in zip(ix,m-y)for _ in range(t)];vv=W[:,K].sum(1);assert len(K)==32 and vv[3]>=6 and min(vv[v]for v in V if v!=3)>=13
  z=p/f'period-subdeck-genuine-h{vv[3]}.json';z.write_text(json.dumps(dict(k=13,m=32,actual_h=int(vv[3]),planes=[[1,list(C[j])]for j in K],hits=list(map(int,vv[:64]))),separators=(',',':')));print('Genuine',i,z,flush=True);break
 print(i,len(ix),'LP/MIP heuristic status',a.status,flush=True)
(p/'period49-native-sources.json').write_text(json.dumps([list(x)for x in use],separators=(',',':')))
