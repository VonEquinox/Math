"""Two independent enumerations: deleting a star leaves a unique-intersection graph. All terminal mergers of multiset blocks vs maximal matched endpoint pairs."""
from itertools import combinations,product
from functools import cache
def matchings(n,U):
 edges=set(U);out=set();ll=list(edges)
 for m in range(n//2+1):
  for chosen in combinations(ll,m):
   ends=set().union(*(set(x)for x in chosen))if chosen else set()
   if len(ends)!=2*m or any(not ends.intersection(e)for e in edges):continue
   out.add(tuple(sorted(chosen)))
 return out
def actual_merge(n,U):
 U=set(U)
 @cache
 def rec(parts):
  possible=[]
  for i,j in combinations(range(len(parts)),2):
   if all(tuple(sorted((x,y)))in U for x in parts[i] for y in parts[j]):possible.append(tuple(sorted(tuple(k)for t,k in enumerate(parts)if t not in(i,j))+[tuple(sorted(parts[i]+parts[j]))]))
  if not possible:
   assert all(len(b)<=2 for b in parts)
   return {tuple(sorted(b for b in parts if len(b)==2))}
  return set().union(*(rec(p)for p in possible))
 return rec(tuple((i,)for i in range(n)))
def run():
 ct=0
 for d in (3,4,5):
  for s in product((0,1),repeat=d):
   E=[x for x in combinations(range(d),2) if s[x[0]]!=s[x[1]]]
   for M in range(1<<len(E)):
    G=[e for j,e in enumerate(E)if M>>j&1];assert matchings(d,G)==actual_merge(d,G);ct+=1
 print('PASS',ct,'all mixed local graphs and terminal contraction schedules in degrees3/4/5')
if __name__=='__main__':run()
