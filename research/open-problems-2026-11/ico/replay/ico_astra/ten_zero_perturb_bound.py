"""The two-sided generic perturbation upper bound for ten distinct nonzero native directions plus one zero source, total positive support >=30 and >=10 short. Tally possible multiplicities of positive rich lines by their true population (3,4,5)."""
from itertools import product
from collections import Counter
from functools import lru_cache
D=[0,6,11,15,18,20,21,22] # true when generic dual has 10 vertices; <10 has <=30 facets; lower cap20 unconditional.
@lru_cache(None)
def cap(k,t):
 if k>=5:return 20
 return min(20,D[k]+t,D[k+1])
@lru_cache(None)
def dmg(A,B):
 return min(cap(k,t)+cap(A-k,B-t) for k in range(A+1)for t in range(B+1))
def main():
 R=Counter();r=[]
 for l3,l4,l5 in product(range(16),range(8),range(3)):
  if 3*l3+6*l4+10*l5>45:continue
  for a4 in range(l4,2*l4+1):
   for a5 in range(l5,5*l5+1):
    a3=l3;T=a3+a4+a5
    if T<9:continue
    out=[]
    for x in range(l3+1):
     for y in range(l4+1):
      A=x+y+l5;B=l3-x+2*(l4-y)+l5
      w=5*a3+4*a4+3*a5+dmg(A,B)
      if 58+w<=100:out.append((x,y,w))
    if out:r.append((l3,l4,l5,a4,a5,T,min(v[2]for v in out),out));R[(l3,l4,l5)]+=1
 print('cardinality admissible triple of line populations',sorted(R),'detailed count',len(r))
 for u in r:print(u)
 return r
if __name__=='__main__':main()
