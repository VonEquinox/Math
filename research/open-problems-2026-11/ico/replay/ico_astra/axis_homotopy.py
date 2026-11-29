"""Exact maximum original axial radius reachable for both missing slack columns with a specified left cone."""
from left_fiber import *
from construct_ico import fl

def run_axis():
 S,J,F0=run();h=[F[f][1] for f in fs];q=list(zip(*[a for a,b in F0]));
 for j in [0,1]:
  # Target at t is h+t*(S_j-h). Add last generator h-S_j with coefficient t to fixed U and match h.
  w=[list(r)+[sub(v,S[i][j])]for i,(r,v)in enumerate(zip(q,h))];T=[list(z) for z in zip(*w)];basis,_=ref(T);rank=len(basis);assert rank==7;best=O;zbest=None
  for sub0 in combinations(range(12),rank):
   if 11 not in sub0:continue
   verts=[i for i in basis];mat=[[w[i][k] for k in sub0]+[h[i]]for i in verts];piv,B=ref(mat)
   if piv!=list(range(rank)):continue
   z=[q[-1] for q in B];
   if any(sign(v)<0 for v in z):continue
   val=z[-1]
   if sign(sub(val,best))<=0:continue
   def dotline(row):
    a=O
    for k,x in zip(sub0,z):a=add(a,mul(row[k],x))
    return a
   assert all(dotline(r)==a for r,a in zip(w,h));best=val;zbest=(sub0,z)
  print('axis',j,'fixed-cone threshold',best,float(fl(best)),'attaining nonnegative basis',zbest,flush=True)
if __name__=='__main__':run_axis()
