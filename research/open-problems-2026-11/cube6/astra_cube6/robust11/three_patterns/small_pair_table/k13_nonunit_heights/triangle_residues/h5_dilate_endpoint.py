"""Positive-only integer scale search at the rational monotone endpoint. Output is always independently checked at all 128 native inputs."""
from pathlib import Path
from itertools import combinations,combinations_with_replacement,permutations,product
import warnings, numpy as np
import scipy.optimize as so
import sys,json
warnings.filterwarnings('ignore');p=Path(__file__).resolve().parent;I=tuple(range(7));R=sorted({tuple(1-t.count(i)for i in I)for t in combinations_with_replacement(I,5)});H=[tuple(map(int,l.split()[1:]))for l in(p.parent.parent/'height_spectrum/h5.txt').read_text().splitlines()[1:]];q=(0,1);S=[(i,)for i in I]+list(combinations(I,2))+list(combinations(I,3));C=[(0,1),(2,5,6)]
def true(u,r):return sum(r[i]for i in u)==1
x0={u:sum(true(u,r)for r in H)for u in S};assert [u for u in S if len(u)==2 and x0[u]==14]==[(0,4),(1,4),(3,4)]
D=[(29 if u==q else 26 if len(u)==3 else 2*x0[u])for u in S]
G12=[]
for h,g in product(permutations(C[0]),permutations(C[1])):
 v=list(I)
 for G,g0 in zip(C,(h,g)):
  for a,b in zip(G,g0):v[a]=b
 G12.append(tuple(v))
groups=[('S2S3',G12),('diagS3',[g for g in G12 if (g[0]==1)==(sum((g[i]>g[j])for i,j in combinations(C[1],2))%2==1)]),('S3',[g for g in G12 if g[0]==0]),('C3xC2',[g for g in G12 if sum((g[i]>g[j])for i,j in combinations(C[1],2))%2==0]),('C3',[g for g in G12 if g[0]==0 and sum((g[i]>g[j])for i,j in combinations(C[1],2))%2==0]),('swap',[g for g in G12 if all(g[i]==i for i in C[1])]),('identity',[I])]
def verify(certs,scale):
 for v in range(128):
  u=tuple(i for i in I if v>>i&1);s=tuple(i for i in I if not(v>>i&1))if len(u)>3 else u;target=0 if not s else (D[S.index(s)]*scale//2);a=sum(n for r,n in certs if true(u,r));assert a==target
 assert sum(n for r,n in certs)==32*scale
if __name__=='__main__':
 for nm,G in groups:
  pool=set(R);roots=[];M=[];sz=[]
  while pool:
   v=min(pool);U=sorted({tuple(v[g[i]]for i in I)for g in G});pool-=set(U);roots.append(U);sz.append(len(U));M.append([sum(true(u,r)for r in U)for u in S])
  mat0=np.array(M,dtype=int).T;ind=[];seen={}
  for j in range(63):
   vk=tuple(mat0[j]);
   if vk not in seen:ind.append(j);seen[vk]=D[j]
   else:assert seen[vk]==D[j]
  mat=mat0[ind];b=np.array(D,dtype=int)[ind];rng=np.random.default_rng(713)
  for m in map(int,sys.argv[1].split(',')):
   if len(sys.argv)>3 and nm not in sys.argv[3].split(','):continue
   for seed in range(2):
    cost=np.zeros(len(roots))if not seed else rng.uniform(0,1,len(roots));z=so.milp(cost,integrality=np.ones(len(roots)),bounds=so.Bounds(0,32*2*m),constraints=so.LinearConstraint(mat,m*b,m*b),options={'threads':1,'time_limit':float(sys.argv[2]),'mip_rel_gap':.5})
    print(nm,'nodes',len(roots),'exact scale try',2*m,'rung',seed,'status',z.status,'has-real',z.x is not None,flush=True)
    if z.x is None:continue
    x=np.rint(z.x).astype(int);cert=[(r,int(t))for o,t in zip(roots,x)if t>0 for r in o];verify(cert,2*m);(p/f'h5-endpoint-scale{2*m}-{nm}.json').write_text(json.dumps({'scale':2*m,'rows':cert},separators=(',',':')));print('SUCCESS exact endpoint at scale',2*m,'symmetry',nm,'distinct',len(cert),'true sheets total',sum(t for r,t in cert),flush=True);break
