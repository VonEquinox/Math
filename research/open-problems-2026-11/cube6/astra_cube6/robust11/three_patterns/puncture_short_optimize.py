"""Find a smaller nonnegative offset deck for the frozen signed example. Check every solution independently of the MILP solver."""
from punctured_strict_residue_primal import *
from fractions import Fraction
import copy,math
r=json.loads((p/'pair-residue11-short-lift.json').read_text());Cs=[tuple(c)for c,b,x in r['rows']];v=np.array([x for c,b,x in r['rows']],int);y=np.array(r['demands']);V=[s for s in range(64)if s not in(0,3)];M=np.array([[row(s,c)for c in Cs]for s in V]);assert np.array_equal(M@v,y)
def grp0(gs):
 save={ident};Q=[ident]
 for h in Q:
  for g in gs:
   z=tuple(h[j]for j in g)
   if z not in save:save.add(z);Q.append(z)
 return sorted(save)
def perm(sw):
 o=list(range(7))
 for cs in sw:
  for i,j in zip(cs,cs[1:]+cs[:1]):o[i]=j
 return tuple(o)
gslist=[('S2S5',[[(0,1)],[(2,3)],[(2,3,4,5,6)]]),('S5',[[(2,3)],[(2,3,4,5,6)]]),('S2S4',[[(0,1)],[(2,3)],[(2,3,4,5)]]),('S4',[[(2,3)],[(2,3,4,5)]]),('S2S3S2',[[(0,1)],[(2,3)],[(2,3,4)],[(5,6)]]),('S3S2',[[(2,3)],[(2,3,4)],[(5,6)]]),('S3',[[(2,3)],[(2,3,4)]]),('S2S2',[[(2,3)],[(4,5)]]),('flip',[[(0,1),(2,3),(4,5)]]),('S2A',[[(0,1)]]),('S2B',[[(2,3)]]),('id',[])]
best=min(r['k'],json.loads((p/'pair-residue11-best-native.json').read_text())['k']); rawSS=[[int(i==j)for j in range(7)]for i in range(7)]
for typ,gg in gslist:
 g=grp0([perm(z)for z in gg]);P={min(tuple(c[i]for i in s)for s in g)for c in Cs};O=[sorted({Cs.index(tuple(c[i]for i in s))for s in g})for c in sorted(P)];A=np.array([M[:,ii].sum(axis=1)for ii in O]).T
 lo=np.array([max([0]+[-v[i]for i in ii])for ii in O]);U=np.unique(A,axis=0);X=np.c_[U,-60*np.ones(len(U),int)];m=milp([0]*len(O)+[1],integrality=np.ones(len(O)+1),bounds=Bounds(np.r_[lo,0],np.full(len(O)+1,best)),constraints=LinearConstraint(X,0,0),options={'time_limit':7})
 if m.x is None:continue
 z=np.rint(m.x).astype(int);z0=np.zeros(len(Cs),int)
 for n,ii in zip(z,O):z0[ii]=n
 t=int(z[-1]);cover=z0+v;K=11+60*t
 assert (M@z0==60*t).all() and min(cover)>=0 and cover.sum()==(29*K+11)//12
 if K<best:
  best=K;print('native finite construction',K,int(cover.sum()),typ,flush=True);(p/'pair-residue11-best-native.json').write_text(json.dumps(dict(k=K,m=int(cover.sum()),rows=[[list(c),int(n)]for c,n in zip(Cs,cover)if n],hits=[int(sum(int(n)*row(s,c)for c,n in zip(Cs,cover)))for s in range(64)])))
