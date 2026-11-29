"""Look for exact period-length covers. Integer optimization is constructive only; every output is checked at all native vertices."""
from collections import defaultdict,Counter
from math import comb
from fractions import Fraction
from itertools import permutations
from pathlib import Path
import numpy as np,json,sys
from scipy.optimize import milp,LinearConstraint,Bounds
def variants(n,m):
 N=n+1
 if m=='Sall':return lambda z:tuple(sorted(z))
 if m=='Svis':return lambda z:tuple(sorted(z[:-1]))+(z[-1],)
 if m.startswith('P'):
  blocks=tuple(map(int,m[1:].split(',')));assert sum(blocks)==N
  ends=np.cumsum([0]+list(blocks))
  return lambda z:sum((tuple(sorted(z[i:j]))for i,j in zip(ends,ends[1:])),())
 if m.startswith('pairs'):
  orig=m[5:];a=int(orig[0]);blockgroup=orig[1:];assert 2*a<=N
  def canon(z):
   u=tuple(tuple(sorted(z[2*j:2*j+2])) for j in range(a)); tail=tuple(z[2*a:])
   if blockgroup=='D':vs=[u[j:]+u[:j] for j in range(a)];v=u[::-1];vs.extend([v[j:]+v[:j] for j in range(a)]);return min(vs)+tail
   if blockgroup=='C':return min(u[j:]+u[:j] for j in range(a))+tail
   if blockgroup=='22':
    assert a==4;f=tuple(sorted(u[:2]));g=tuple(sorted(u[2:]));return f+g+tail
   if blockgroup=='P':return u+tail
   if blockgroup=='E22':return min(u,tuple((u[1],u[0],u[3],u[2])))+tail
   raise ValueError(m)
  return canon
 if m=='D4D4':
  def d4(v):
   return min(w[j:]+w[:j] for w in (v,v[::-1])for j in range(4))
  return lambda z:d4(z[:4])+d4(z[4:8])+(z[-1],)
 if m=='D5D4':
  def dh(v):return min(w[j:]+w[:j]for w in(v,v[::-1])for j in range(len(v)))
  return lambda z:dh(z[:5])+dh(z[5:])
 if m=='C5D4':
  def d4(v):return min(w[j:]+w[:j]for w in(v,v[::-1])for j in range(4))
  return lambda z:min(z[j:5]+z[:j]for j in range(5))+d4(z[5:])
 if m.startswith('aff'):
  assert n==8
  # matrices GL(3,2) and translations on first eight native labels; hidden ninth stays fixed.
  mats=[]
  for a in range(1,8):
   for b in range(1,8):
    if b==a:continue
    for c in range(1,8):
     if c in [a,b,a^b]:continue
     if m=='aff0' and (a not in (1,2,4) or b not in(1,2,4) or c not in(1,2,4)):continue
     fs=[(a if x&1 else 0)^(b if x&2 else 0)^(c if x&4 else 0)for x in range(8)]
     for tr in range(8)if m!='affGL'else [0]:mats.append([y^tr for y in fs])
  def ky(z):
   return min(tuple(z[x]for x in q)for q in mats)+(z[-1],)
  return ky
 if m.startswith('block'):
  a=int(m[5:]);return lambda z:tuple(sorted(z[:a]))+tuple(sorted(z[a:]))
 if m.startswith('fix'):
  a=int(m[3:]);return lambda z:tuple(sorted(z[:a]))+tuple(z[a:])
 if m.startswith('cycle') or m.startswith('dihe'):
  a=int(m[5:]) if m.startswith('cycle')else int(m[4:]);di=m.startswith('dihe')
  def key(z):
   w=tuple(z[:a]);r=tuple(z[a:]);ww=[w[j:]+w[:j]for j in range(a)]
   if di:w=w[::-1];ww+=[w[j:]+w[:j]for j in range(a)]
   return min(ww)+r
  return key
 raise ValueError(m)
def comp(n,s):
 if n==1:yield (s,)
 else:
  for a in range(s+1):
   for z in comp(n-1,s-a):yield(a,)+z
def run(n,m,limit,staronly):
 N=n+1;H=sum(Fraction(1,j)for j in range(1,n+1));k=H.denominator;target=H.numerator
 key=variants(n,m);G=defaultdict(list)
 for b in comp(N,n-1):
  z=tuple(1-x for x in b)
  # In augmented S_(n+1), a star in the native chart is a vector having at most two entries <=-1;
  # note 0 entries are allowed in any count. Omit one negative to obtain the native one-star description.
  if staronly and sum(x<0 for x in z)>2:continue
  G[key(z)].append(z)
 groups=[z for z in G.values()if len(z)<=target]
 pts=np.array([[(s>>j)&1 for j in range(n)]for s in range(1,1<<n)],dtype=np.int16)
 tab=[[len(z)]+np.count_nonzero(pts@np.array(z,dtype=np.int16)[:,:n].T==1,axis=1).tolist() for z in groups]
 A=np.array(tab,dtype=np.int32).T;rhs=np.array([target]+[k]*(len(pts)),dtype=np.int32)
 ids=np.unique(A,axis=0,return_index=True)[1];B=A[ids];r=milp(np.zeros(len(groups)),integrality=np.ones(len(groups)),constraints=LinearConstraint(B.astype(float),rhs[ids],rhs[ids]),bounds=Bounds(0,target//A[0]),options={'time_limit':limit,'presolve':True,'mip_rel_gap':0.0,'threads':1})
 print('period',n,'sym',m,'cols',len(groups),'rows',len(B),'status',r.status,'primal',r.x is not None,flush=True)
 if r.x is None:return False
 x=np.rint(r.x).astype(np.int64);assert np.all(x>=0) and np.all(A @ x ==rhs)
 cols=[{'normal':list(z[:-1]),'multiplicity':int(y)}for zs,y in zip(groups,x) if y for z in zs];cov=Counter()
 for c in cols:
  for j,rr in enumerate(pts.tolist(),1):
   if sum(a*b for a,b in zip(c['normal'],rr))==1:cov[j]+=c['multiplicity']
 assert len(cov)==(1<<n)-1 and set(cov.values())=={k} and sum(z['multiplicity']for z in cols)==target
 res=dict(n=n,k=k,size=target,uniform=True,group=m,target_optimal='harmonic equality, k minimum allowed by integrality',planes=cols)
 folder=Path(__file__).parent/'certificate_examples';(folder/f'first_period_n{n}_k{k}.json').write_text(json.dumps(res,separators=(',',':'))+'\n')
 return True
if __name__=='__main__':
 n=int(sys.argv[1]);lim=float(sys.argv[2]);m=['Sall','Svis']+[f'block{a}'for a in range(2,(n+1)//2+1)]+[f'fix{n-1}',f'fix{n-2}',f'dihe{n+1}',f'dihe{n}',f'cycle{n+1}',f'cycle{n}']
 for name in m:
  if run(n,name,lim,False):break
