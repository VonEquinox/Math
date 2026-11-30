"""Exact joint reconstruction from six true face evaluation rows. Only the
one remaining seven-vertex reconstructed hull is needed."""
from replay_common import *
import json
p0=(P/'t11_seven_physical_extra.py').read_text()
exec(p0[p0.index('FULL='):p0.index('C=Counter();live')])
p0=(P/'verify_t11_pure8_plus4_independent.py').read_text()
exec(p0[p0.index('def min0'):p0.index('def gauge')])
D=json.loads((P/'t11_seven_physical_extra_candidates.json').read_text())
C=Counter();live=[]
for q,f,k,TF,idx in D:
 J=list(bits(q));G,Rs,_,g=conj(q,f,k,TF)[idx];assert len(G)==6 and g is None
 bas=ref(G)[0];assert len(bas)==4
 np=0;cs=[];ds=[];ok=True
 for r in range(32):
  K=[i for i in range(6)if Rs[i]>>r&1]
  Y=[[*(G[i][j]for i in K),Smat[r][J[j]]]for j in bas]
  p,T=ref(Y);assert len(K)not in p
  a=[O]*6
  for i,v in zip(p,T):a[K[i]]=v[-1]
  cs.append(a);Z=[]
  for i in range(len(K)):
   if i in p:continue
   v=[O]*6;v[K[i]]=I
   for j,t in zip(p,T):v[K[j]]=neg(t[i])
   Z.append((np,v));np+=1
  ds.append(Z)
 print('terminal joint source affine variables',q,k,np,flush=True)
 eq=[];neq={}
 for j,a in enumerate(A):
  for i in range(6):
   z=[O]*(np+1);z[-1]=sumq(mul((x,0),c[i])for x,c in zip(a,cs)if x)
   for x,E in zip(a,ds):
    if not x:continue
    for h,b in E:z[h]=sumq((z[h],mul((x,0),b[i])))
   if f>>j&1:neq[j,i]=z
   elif any(z0!=O for z0 in z):eq.append(z)
 p,E=ref(eq)if eq else ([],[])
 if np in p:C['joint zero rows inconsistent']+=1;continue
 free=[j for j in range(np)if j not in p];d=len(free)
 def reduce(z):
  z=list(z)
  for h,L in zip(p,E):
   if z[h]!=O:z=[sub(a,mul(z[h],b))for a,b in zip(z,L)]
  return tuple(z[i]for i in (*free,np))
 N=tuple(reduce(z)for z in neq.values())
 if any(not any(x!=O for x in g)for g in N):C['mandatory zero after joint equations']+=1;continue
 poly=[]
 for a,B0 in zip(cs,ds):
  for i in range(6):
   z=[O]*(np+1);z[-1]=a[i]
   for h,L in B0:z[h]=L[i]
   z=reduce(z)
   if any(x!=O for x in z):poly.append((z,False))
 print('terminal exact joint positivity',q,k,'free',d,'linear nonnegative rows',len(poly),flush=True)
 if not fm(poly,d):C['infeasible nonnegative joint']+=1;continue
 vals={L for L in N};print('mandatory projections:',len(vals),flush=True)
 if any(not fm(poly+[(v,True)],d)and not fm(poly+[(tuple(map(neg,v)),True)],d)for v in vals):C['nonnegative mandatory zero']+=1;continue
 C['live']+=1;live.append((q,f,k,TF,idx));print('still live after exact joint nonnegative equations',q,k)
print('joint exact Qphi fixed six facet calibration',dict(C),'remaining',live,flush=True)
(P/'t11_seven_joint_exact_candidates.json').write_text(json.dumps(live,separators=(',',':'))+'\n')
