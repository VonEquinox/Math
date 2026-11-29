"""14-cell Farkas obstruction: no first-order increase of either restored axial radius at the explicit point, even when BOTH factors vary nonnegatively."""
from tangent_axis import *
from construct_ico import neg

def su(terms):
 z=O
 for x in terms:z=add(z,x)
 return z
Y={(1,0):(-4,-4),(1,4):(-1,-1),(1,5):(1,1),(3,0):(-4,-4),(3,4):(1,1),(3,5):(-1,-1),(16,0):(4,0),(16,5):(-1,0),(16,8):(-2,-1),(16,20):(-1,0),(20,0):(4,0),(20,4):(-1,0),(20,14):(-2,-1),(20,26):(-1,0)}

def run():
 X,V,S,t=start(exact=True);m=32;n=30;r=11;P={(i,j):Y.get((i,j),O) for i in range(m) for j in range(n)}
 for i in range(m):
  for l in range(r):
   q=su(mul(P[i,j],V[l][j]) for j in range(n));assert sign(q)==0 if X[i][l]!=O else sign(q)<=0,(i,l,q)
 for l in range(r):
  for j in range(n):
   q=su(mul(P[i,j],X[i][l]) for i in range(m));assert sign(q)==0 if V[l][j]!=O else sign(q)<=0,(l,j,q)
 val=su(mul(P[i,0],sub(S[i][0],U))for i in range(m));assert sign(val)>0;print('VERIFIED exact dual Y with 14 entries, all 682 derivative signs, <Y,D>=',val,'strictly positive. First-order dt_0>0 impossible even if dt_1 arbitrary and both factors may move. Reflect to interchange endpoints.',flush=True)
if __name__=='__main__':run()
