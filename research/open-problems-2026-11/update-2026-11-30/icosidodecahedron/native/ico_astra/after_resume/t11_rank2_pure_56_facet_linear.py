"""Joint affine necessary extension of FIVE raw slots to all five known proper case columns."""
from real_rays import *
from original_eleven_cone_game import A
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
import json
Smat=data0()[0];S=list(zip(*Smat));B=ref(S)[0];V=[tuple(v[j]for j in B)for v in S];I=(F(1),F(0));ALL=(1<<30)-1
def ii(q):return [j for j in range(q.bit_length())if q>>j&1]
def dot(v,w):return sumq(mul(x,y)for x,y in zip(v,w)if x!=O and y!=O)
@lru_cache(None)
def row(q,f):
 ks=ii(f);assert len(ks)==2
 p=ref([V[j]for j in ii(q)])[0];assert len(p)==3
 w=ker([[V[j][i]for i in p]for j in ks]);assert len(w)==1
 W=[dot(w[0],(V[j][i]for i in p))for j in ii(q)]
 s=next(z for z in W if z!=O)
 v=tuple(div(z,s)for z in W);assert all(sign(z)>=0 for z in v);return v
D=json.loads((P/'t11_rank2_pure_56_facet_candidates.json').read_text())
L={}
for q,f,R in D:
 if q in L:continue
 X=[]
 for i,j in combinations(ii(q),2):
  u,w=V[i],V[j];p=ref([u,w])[0];assert len(p)==2
  Z=[V[k]for k in ii(q)]
  pp=ref(Z)[0];assert len(pp)==3
  F=ker([[a[k] for k in pp]for a in (u,w)])[0]
  h=[dot(F,[a[k] for k in pp])for a in Z]
  if len({sign(x)for x in h})==2:X.append(sum(1<<k for k,a in zip(ii(q),h)if a==O))
 assert len(X)==5;L[q]=X
C=Counter();live=[]
for q,f,R in D:
 J=ii(q);G=[row(q,b)for b in L[q]];p=ref(list(zip(*G)))[0];assert len(p)==3
 Df=ref(G)[0];assert len(Df)==3
 num=0;base=[];terms=[];ok=True
 # F_i(s_j) is fixed; solving six US coefficients per physical slack row
 for r in range(32):
  K=[i for i in range(5)if R[i]>>r&1]
  Z=[[*(G[i][j]for i in K),Smat[r][J[j]]]for j in Df]
  piv,L0=ref(Z)
  if len(K) in piv:ok=False;break
  const=[O]*5;E=[]
  for i,z in zip(piv,L0):const[K[i]]=z[-1]
  for k in range(len(K)):
   if k in piv:continue
   v=[O]*5;v[K[k]]=I
   for i,z in zip(piv,L0):v[K[i]]=neg(z[k])
   E.append((num,v));num+=1
  if not E and any(sign(z)<0 for z in const):ok=False;break
  base.append(const);terms.append(E)
 if not ok: C['raw reconstruction fail',f.bit_count()]+=1;continue
 eq=[];neq=[]
 for j,a in enumerate(A):
  for i in range(5):
   z=[O]*(num+1);z[-1]=sumq(mul((x,0),base[r][i])for r,x in enumerate(a)if x)
   for r,x in enumerate(a):
    if not x:continue
    for k,v in terms[r]:
     if v[i]!=O:z[k]=sumq((z[k],mul((x,0),v[i])))
   if f>>j&1:neq.append((j,i,z))
   elif any(x!=O for x in z):eq.append(z)
 ep,er=ref(eq)if eq else ([],[])
 if num in ep:C['joint pure equality fail',f.bit_count()]+=1;continue
 def reduce(z):
  z=list(z)
  for k,u in zip(ep,er):
   c=z[k]
   if c!=O:z=[sub(a,mul(c,b))for a,b in zip(z,u)]
  return z
 T={(j,i):reduce(z)for j,i,z in neq}
 if any(not any(z0!=O for z0 in z)for z in T.values()):C['joint mandatory residual zero',f.bit_count()]+=1;continue
 C['live',f.bit_count()]+=1;C['free degrees',num-len(ep)]+=1
 live.append((q,f,num,len(ep)))
print('proper grid five original factors joint Qphi rank',dict(C),'live',len(live),flush=True)
(P/'t11_rank2_pure_56_facet_linear_candidates.json').write_text(json.dumps(live,separators=(',',':'))+'\n')
