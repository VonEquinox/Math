"""Exact GLOBAL rank-two residual coupling before NMF. For SSS, the three true nonparallel quotient rays have actual residual columns v_i with v1+v2+v3=0 after nonzero scalings, and any two are independent. Each v_i must be achievable by a raw sheet in its own row-limited partial-balance space, and every truly failed K block must be nonzero somewhere. For DS test the same on two independent true columns under the shared positive source restriction. Only proven failures returned; unknown support rays may be enlarged."""
from polar_2L3_four_minor import *
from polar_2L3_exact_five import geometry,masks
from itertools import combinations
from fractions import Fraction
from functools import lru_cache

def rb(A):
 if not A:return ()
 p,R=ref(A);return tuple(tuple(r)for r in R[:len(p)])
@lru_cache(None)
def residual(D,r,K):
 js=list(bits(r));pos=[k for j in K for k in Bc[j]];k0={u for j in Bc if j not in D for u in Bc[j]};B=ker([[v[i]for i in js]for k,v in enumerate(Bal)if k in k0]);return rb([tuple(qdot([Bal[k][i]for i in js],b)for k in pos)for b in B]);
@lru_cache(None)
def stress(E,kk):
 m=len(E);n=2*kk;dim=[len(z)for z in E];
 if 0 in dim:return 'zero_residual'
 k=sum(dim);flat=[v for z in E for v in z]
 B=ker(list(zip(*flat)))if m==3 else [tuple(one if i==j else O for j in range(k))for i in range(k)];assert m in (2,3)
 if not B:return 'no_three_ray_relation'
 W=[]
 for w in B:
  p=0;V=[]
  for H2 in E:
   v=tuple(qdot(y,w[p:p+len(H2)])for y in zip(*H2));p+=len(H2);V.append(v)
  if m==3:assert all(sumq(c)==O for c in zip(*V))
  W.append(V)
 if any(not any(any(z!=O for p in v for z in p[2*k:2*k+2])for v in W)for k in range(kk)):return 'true_failure_forced_balanced'
 # Nonzero polynomial (one of the 2x2 minors) in homogeneous coordinates on the allowable tuple space. Test basis vectors and *all* pairwise sums exactly, which determines every quadratic coefficient.
 for i,u in enumerate(W):
  for j in range(i+1):
   v=W[j];a,b=([add(x,y)for x,y in zip(u[h],v[h])]for h in(0,1))if i!=j else u[:2];
   if len(rb([a,b]))==2:return 'possible'
 return 'no_independent_residual_pair'
def shape(K,p,mode,R):
 ik=0;G=groups(mode);E=[]
 for g in G:
  t=reduce(or_,(p[a]for a in g),0);D=tuple(j for j in K if not(t>>j&1));mask=reduce(lambda a,b:a&b,(R[a]for a in g));E.append(residual(D,mask,K))
 return stress(tuple(E),len(K))
def x5(mode):
 A=json.loads((h/f'polar_r2_2l3_{mode}_5.json').read_text());O0=[]
 for K,sz,n,z,rel in A:
  K=tuple(K)
  for p,m in rel:
   U=geometry(K,tuple(p));q=[sum(1<<j for i,j in enumerate(K)if t>>i&1)for t in p];R=[reduce(or_,map(masks,l),0)for l in U];w=shape(K,q,mode,R);O0.append([K,p,m,w]);print('five',K,p,mode,w,flush=True)
 (h/f'polar_2L3_stress5_{mode}.json').write_text(json.dumps(O0)+'\n')
def x4(mode,sh,mod):
 A=json.loads((h/f'polar_r2_2l3_{mode}_4.json').read_text());n=0;out=[]
 for u,(K,sz,n0,z,n0s)in enumerate(A):
  if u%mod!=sh:continue
  K=tuple(K);tag='_'.join(map(str,K));st=Counter();R=[];ff=h/f'polar_2L3_fminor_{mode}_{tag}.json'
  if not ff.exists():print('WAIT missing prior',K,flush=True);continue
  T=json.loads(ff.read_text());
  for p,size,ids in T['keep']:
   pr,q=canonical(K,tuple(p));F=faces0(K,pr);mp={};
   for i,x in enumerate(pr):mp.setdefault(x,[]).append(i)
   li=[mp[t].pop(0)if t else None for t in q];ok=[]
   for j in ids:
    fs=F[j][1];M=[fs[i][0]if i is not None else 0 for i in li];w=shape(K,q,mode,M);st[w]+=1
    if w=='possible':ok.append(j)
   if ok:R.append([p,size,ok])
  print('four',K,mode,dict(st),'physical color profiles remaining',len(R),flush=True);(h/f'polar_2L3_stress4_{mode}_{tag}.json').write_text(json.dumps({'K':K,'status':dict(st),'keep':R},separators=(',',':'))+'\n')
if __name__=='__main__':
 mode=sys.argv[1];
 if len(sys.argv)==2:x5(mode)
 else:x4(mode,*map(int,sys.argv[2:]))
