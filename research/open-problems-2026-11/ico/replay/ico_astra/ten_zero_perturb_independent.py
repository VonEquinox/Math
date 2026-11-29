"""Complete independent enumeration of positive-line types, with the two correlated (opposite) perturbation directions, exact edge/triangle forcing, and separate proof of the small graph penalty. Uses no projective-point charts."""
from functools import lru_cache
from itertools import product
from math import comb
hs=(3,4,5)
@lru_cache(None)
def damage(k,t):
 vals=[20] # dual <=9 actual vertices: <=30 facets
 for m in range(k,16): # generic polar has 10 vertices and min degree 6; complement max degree 3
  v=max(4*m,6*m-comb(m,2));vals.append(v+(t if m==k else 0))
 return min(vals)
def pair_damage(L,side):
 # side entries (number of off-source allocations 2/5 or 2/4); all five-lines have 2/3
 d={(0,0,0,0)}
 for i,c in enumerate(L):
  for j in range(c):
   if i==0:a,b=((1,0),(0,0))if j<side[0]else((0,1),(0,0))
   elif i==1:a,b=((1,0),(0,0))if j<side[1]else((0,1),(0,1))
   else:a,b=(1,0),(0,1)
   d={(x+A,y+B,z+C,w+D) for x,y,z,w in d for (A,B),(C,D)in [(a,b),(b,a)]}
 return min(damage(k,t)+damage(j,s)for k,t,j,s in d)
def main():
 res=set();detail=[]
 for a,b,c in product(range(16),range(8),range(3)):
  if 3*a+6*b+10*c>45:continue
  for w4,w5 in product(range(b,2*b+1),range(c,5*c+1)):
   t=a+w4+w5
   if t<9 or 5*a+4*w4+3*w5>42:continue
   for x,y in product(range(a+1),range(b+1)):
    v=pair_damage((a,b,c),(x,y))
    if 58+5*a+4*w4+3*w5+v<=100:res.add((a,b,c,w4,w5));detail.append((a,b,c,w4,w5,x,y,v))
 assert res=={(0,0,2,0,9),(0,2,1,4,5)},res
 print('PASS direct integral penalty calc for every unsigned line profile, local-positive counts and actual correlated +/- native plane signs; only (2 five-lines with total 9 positive triples) or (5,4,4 with 5+2+2 positive triples). Admissible profile tuples',detail,flush=True)
if __name__=='__main__':main()
