'''Independent small exact proof: explicit six positive six-edge relations, but four target-plane normals have nonzero golden-integer determinant. No full-polytope or separating-hyperplane enumerations needed.'''
import refined_cnf
from construct_ico import O,U,neg,mul,add,sub,sign
from reflection_search import vs
from residual_screen import div
from itertools import combinations,permutations
from pathlib import Path
from fractions import Fraction as Q
import json
H=Path(__file__).parent
def det(A):
 if not A:return U
 x=O
 for j,v in enumerate(A[0]):
  d=mul(v,det([r[:j]+r[j+1:]for r in A[1:]]));x=add(x,neg(d)if j&1 else d)
 return x
def circuit(cols):
 a=[[c[i]for c in cols]for i in range(4)];d=len(cols);r=0;ps=[]
 for j in range(d):
  t=next((u for u in range(r,4)if a[u][j]!=O),None)
  if t is None:continue
  a[r],a[t]=a[t],a[r];m=a[r][j];a[r]=[div(v,m)for v in a[r]]
  for u in range(4):
   if u!=r and a[u][j]!=O:s=a[u][j];a[u]=[sub(x,mul(s,y))for x,y in zip(a[u],a[r])]
  r+=1;ps.append(j)
 if r!=d-1:return
 f=next(i for i in range(d)if i not in ps);z=[O]*d;z[f]=U
 for h,j in enumerate(ps):z[j]=neg(a[h][f])
 return z if all(sign(x)>0 for x in z)else None
def go():
 pp=json.loads((H/'gale_joint_cycle_example.json').read_text())['paths'];V=[p+(U,)for p in vs];norm=[];cert=[]
 for P in pp:
  cols=[V[g]for g in P];s=[det([list(c[:j]+c[j+1:])for c in cols])for j in range(4)];w=[neg(v)if j%2 else v for j,v in enumerate(s)];assert any(v!=O for v in w)
  for v in cols:
   assert sumq(mul(x,y)for x,y in zip(w,v))==O
  norm.append(w)
 D=det(norm);assert D!=O
 for t,u in combinations(range(4),2):
  code=pp[t]+pp[u];Y=[[neg(x)if k%2 else x for x in V[i]]for k,i in enumerate(code)];s=[O]*6
  for d in range(2,6):
   for h in combinations(range(6),d):
    v=circuit([Y[i]for i in h])
    if v:
     for i,x in zip(h,v):s[i]=add(s[i],x)
  assert all(sign(x)>0 for x in s)
  assert all(sumq(mul(s[i],Y[i][d])for i in range(6))==O for d in range(4))
  cert.append({'paths':[t,u],'positive_scales':[[str(a),str(b)]for a,b in s]})
 print('target indices',pp,'primitive unnormalized golden-plane coefficient determinant',D,'nonzero. Six distinct explicit positive six-edge kernel vectors independently verified exactly.')
 (H/'gale_joint_cycle_positive_relations.json').write_text(json.dumps({'paths':pp,'normals':norm,'determinant':D,'positive_cycle_witnesses':cert},indent=1)+'\n')
def sumq(seq):
 h=O
 for g in seq:h=add(h,g)
 return h
if __name__=='__main__':go()
