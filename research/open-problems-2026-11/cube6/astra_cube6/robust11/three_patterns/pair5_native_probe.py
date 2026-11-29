"""Find actual integral 25-sheet covers after a disjoint B-B cut contraction. A timeout is NEVER negative evidence. Symmetry applies only to upper constructions."""
from pathlib import Path
from itertools import permutations,combinations_with_replacement
import numpy as np,scipy.optimize as so,sys,json
p=Path(__file__).resolve().parent;q=3;N=6
U={tuple(1-z.count(j)for j in range(N))for z in combinations_with_replacement(range(N),N-2)}
def mul(z,c):return tuple(c[z[j]]for j in range(N))
def allgroup(gg):
 G={tuple(range(N))};old=set()
 while len(G)!=len(old):
  old=set(G);G.update(mul(a,b)for a in old for b in gg)
 return G
def hit(c,v):return int(sum(c[i]for i in range(N-1)if v>>i&1)==1)
V=[i for i in range(1,32)if i!=q];rep0=(0,1,2,3,4,5);gens=[(1,0,2,3,4,5),(0,1,3,4,5,2),(0,1,3,2,4,5),(0,1,3,2,5,4),(0,1,3,4,2,5),(1,0,3,2,5,4)]
p0=int(sys.argv[1])if len(sys.argv)>1 else 0;tl=float(sys.argv[2])if len(sys.argv)>2 else 7
for gg in ([0,1,2],[0,1],[0,3],[0,4],[5],[0],[3],[2],[4],[]) [p0:]:
 G=allgroup([gens[j]for j in gg]);pending=set(U);H=[]
 while pending:
  c=min(pending);O={mul(g,c)for g in G};H.append(sorted(O));pending-=O
 M=np.array([[sum(hit(c,v)for c in orb)for orb in H]for v in V+[q]]+[[len(orb)for orb in H]],dtype=int);n=len(H)
 for h in(2,3,4,5,0,1):
  outf=p/f'pair5-unit-25-h{h}.json'
  if outf.exists():continue
  b=np.array([11]*len(V)+[h,25]);ub=np.array([30]*len(V)+[h,25])
  sol=so.milp(np.zeros(n),integrality=np.ones(n),constraints=so.LinearConstraint(M,b,ub),bounds=so.Bounds(np.zeros(n),np.array([25//len(z)for z in H])),options={'time_limit':tl,'presolve':True});ok=sol.x is not None
  print('group',len(G),gg,'h',h,'status',sol.status,'nodes',sol.get('mip_node_count'),flush=True)
  if ok:
   a=np.rint(sol.x).astype(int);assert (a>=0).all()and (M@a>=b).all()and (M@a<=ub).all()
   rows=[c for x,orb in zip(a,H)for _ in range(x)for c in orb];T=[sum(hit(c,v)for c in rows)for v in range(32)];assert len(rows)==25 and T[0]==0 and T[q]==h and min(T[v]for v in V)>=11
   outf.write_text(json.dumps({'dim':5,'q':q,'h':h,'rows':rows,'native_counts':T},indent=1)+'\n');print('VERIFIED',h,flush=True)
