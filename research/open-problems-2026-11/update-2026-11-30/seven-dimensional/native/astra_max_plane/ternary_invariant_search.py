'''Search for HWW ternary 3-covers invariant under permutations of m=d-1 labels.
Verified positive candidates only (MILP rejection does not certify global infeasibility).
Try all additive normals uniform on a distinguished subset and on its complement, plus a free last coord. Completeness FOR THESE TYPES ONLY by positive-vertex span extension.
'''
import itertools as I,sys,math,numpy as np,time
from collections import Counter
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix
from fractions import Fraction
m=int(sys.argv[1]) if len(sys.argv)>1 else 4
tlim=int(sys.argv[2]) if len(sys.argv)>2 else 120
goal=2*m+7
# target group orbit representative, and distinguished subset position
verts=[(u,v,z) for u in range(m+1) for v in range(m+1-u) for z in range(3) if u+v+z]
Vs=np.array(verts); pools=[]; vecs=[]; weights=[]; cache={}
def add(a,b,c,den,h):
 if not den:return
 if den<0:a,b,c,den=(-t for t in (a,b,c,den))
 if not h:a=0
 if not a and h:return # lives in singleton class already
 g=math.gcd(math.gcd(a,b),math.gcd(c,den));a//=g;b//=g;c//=g;den//=g
 if 2*h==m and a<0:return add(-a,b+a,c,den,h)
 key=(a,b,c,den,h)
 if key in cache:return
 cache[key]=None
 # a*distinguished sum + b*entire ordinary sum + c*z=den
 targets=np.array([a*j+b*(u+2*v)+c*z==den for u,v,z in verts for j in range(2*h+1)],dtype=bool).reshape(len(verts),-1)
 hits=(D[h]*targets).sum(axis=1);cost=math.comb(m,h)
 if not any(hits):return
 crit=tuple(hits.tolist()),cost
 if crit in cache:return
 cache[crit]=True;pools.append(key);vecs.append(hits);weights.append(cost)
D={}
for h in range(m//2+1):
 if math.comb(m,h)>goal:break
 M=np.array([[sum(math.comb(u,i)*math.comb(v,l)*math.comb(m-u-v,h-i-l) for i in range(min(h,u)+1) for l in range(min(h-i,v)+1) if 0<=h-i-l<=m-u-v and i+2*l==j) for j in range(2*h+1)] for (u,v,z) in verts]);D[h]=M
 coeff=sorted({(j,u+2*v,z) for idx,(u,v,z) in enumerate(verts) for j in range(2*h+1) if M[idx,j]})
 if h==0:
  for (_,s,z),(_,S,Z) in I.combinations(coeff,2):add(0,Z-z,s-S,s*Z-z*S,h)
 else:
  # (x-y) cross (x-t), then dot x. Python loop only over small compressed compressed triples.
  for i,j in I.combinations(range(len(coeff)),2):
   x,y,z=coeff[i];dx,dy,dz=(u-v for u,v in zip(coeff[j],coeff[i]));
   for X,Y,Z in coeff[j+1:]:
    ex,ey,ez=X-x,Y-y,Z-z
    a,b,c=dy*ez-dz*ey,dz*ex-dx*ez,dx*ey-dy*ex
    add(a,b,c,a*x+b*y+c*z,h)
 print('h',h,'compressed input',len(coeff),'price',math.comb(m,h),'candidates sum',len(pools),flush=True)
w=np.array(weights);A=np.array(vecs,dtype=np.int16).T
# At cost c a column dominated at EVERY point by another single column of cost <=c can be removed.
keep=[]
for j in range(A.shape[1]):
 ids=np.where(w<=w[j])[0];u=ids[np.all(A[:,ids]>=A[:,j,None],axis=0)];
 if not any(i!=j and (w[i]<w[j] or any(A[:,i]>A[:,j])) for i in u):keep.append(j)
A=A[:,keep];w=w[keep];pool=[pools[j] for j in keep];print('maximal/dominance candidates',len(w),'vertices',len(verts),flush=True)
# levels already include all 3^d-1 original points via their G-orbit, not an averaged relaxation
res=milp(w,integrality=np.ones(len(w)),bounds=Bounds(np.zeros(len(w)),np.minimum(3,goal//w)),constraints=[LinearConstraint(csc_matrix(A),np.full(len(verts),3),np.full(len(verts),np.inf)),LinearConstraint(w,-np.inf,goal)], options={'time_limit':tlim,'mip_rel_gap':0,'disp':False})
print('milp status:',res.message,flush=True)
if res.x is not None:
 x=np.rint(res.x).astype(int);size=w@x;assert (A@x>=3).all() and size<=goal
 rows=[]
 for i,xi in enumerate(x):
  if not xi:continue
  a,b,c,den,h=pool[i];print('orbit',pool[i],'copies',xi,flush=True)
  for inds in I.combinations(range(m),h):rows.extend([([b+a*(j in inds) for j in range(m)]+[c],den)]*int(xi))
 count=Counter(sum(sum(a*b for a,b in zip(r,v))==D for r,D in rows) for v in I.product(range(3),repeat=m+1) if any(v))
 assert min(count)>=3 and len(rows)==size;print('EXACT verified',size,count)
