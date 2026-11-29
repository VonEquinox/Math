"""Before full graph geometry, bound each four-layer signature by labelled integer weights from any source, on ALL legitimate 7D orientations. Their proposer is not part of the proof. Weights are symmetrized over the graph stabilizer, with a common downward-free integer scale. Filtering an actual solution via any profile is always conservative."""
from itertools import combinations,permutations
from pathlib import Path
import numpy as np,sys,json,subprocess,math
from seven19_layers import signatures
from seven19_graph_transfer import forbidden_fold
P=Path(__file__).resolve().parent
def run(g,b,fs,pr,out,exe):
 out=Path(out);out.mkdir(exist_ok=True,parents=True);G=json.load(open(pr));assert int(G['g'])==g;F=list(combinations(range(8),2));E=[e for j,e in enumerate(F)if g>>j&1];au=[p for p in permutations(range(8))if {tuple(sorted((p[i],p[j])))for i,j in E}==set(E)];per=np.array([[min(w:=sum(1<<p[i]for i in range(8)if s>>i&1),255^w)-1 for s in range(1,128)] for p in au]);N=np.array([[s>>i&1 for i in range(8)]for s in range(1,128)]);req=7-np.array([N[:,i]!=N[:,j]for i,j in E]).sum(axis=0)
 Y=set()
 for y in G['weights']:
  y=np.array(y)[per].sum(axis=0);z=np.gcd.reduce(y);assert z>0;y//=z
  # scale to small bounded integers for overflow-safe, complete fresh source pricing.
  if max(y)>50000:y=np.rint(y*30000./max(y)).astype(int)
  assert min(y)>=0 and max(y)*127<2**30;Y.add(tuple(map(int,y)))
 if G.get('final_integer'):
  W=np.array(G['weights'],dtype=int);assert np.all(W>=0)and W.max()*127<2**30 and sorted(set(map(tuple,W)))==list(map(tuple,W)) and all(np.all(w[per]==w)for w in W)
 else:W=np.array(sorted(Y))
 T=[tuple(map(int,s.split()[:4]))for s in Path(b).read_text().splitlines()];Z=Path(fs).read_text().splitlines();I=[[(i,m)for i,m in (map(int,a.split(':'))for a in k.split('|')[1].split())]for k in Z];H=signatures();ids=sorted({i for k in I for i,m in k});A=[(i,d,*a)for i in ids for d,*a in H[T[i]]];nf=forbidden_fold(g)
 with (out/'in').open('w')as f:
  def row(a):print(*a,file=f)
  row((len(W),len(T),len(au),len(nf),len(A)));[row(p)for p in au];[row((q%(1<<64),q>>64))for q in nf];[row(y)for y in W];[row(a)for a in A]
 subprocess.run([exe,out/'in',out/'max'],check=True);M=np.loadtxt(out/'max',dtype=np.int64);target=W@req;remaining=[];kill={};bounds={}
 for j,prof in enumerate(I):
  v=sum(m*M[i]for i,m in prof);gap=v-target
  if min(gap)<0:kill[j]=int(np.argmin(gap));continue
  remaining.append(j)
  for i,m in prof:
   if i in bounds:bounds[i]=np.minimum(bounds[i],M[i]-gap)
   else:bounds[i]=M[i]-gap
 res=dict(graph=g,ids=remaining,weights=W.tolist(),bounds={i:q.tolist()for i,q in bounds.items()},killed=kill);(out/'proof').write_text(json.dumps(res,separators=(',',':')));(out/'ids').write_text(json.dumps(remaining));(out/'spec').write_text(''.join(Z[i]+'\n'for i in remaining));print('raw integer prices',g,len(W),'valid',len(remaining),'of',len(I),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),*sys.argv[2:])
