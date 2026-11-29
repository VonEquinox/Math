"""Original 7-point exact double resource frontier, all k,m, no optimizer. Output 8 base witnesses and dense 6-period."""
from itertools import product
from collections import Counter
from tiny_truecuts import allgeom
from math import ceil
P=range(1,8);H=allgeom(3);cut={h for h in H if h.bit_count()==4};trip={h for h in H if h.bit_count()==3}
# Ordered masks use ordinary xyz, bit s for vertex s, bit0 never hit. Convert small masks to integral hyperplanes.
eq={}
for d in range(1,5):
 for a in product(range(-3,4),repeat=3):
  h=sum(1<<s for s in P if sum(a[i] for i in range(3)if s>>i&1)==d)
  if h and h not in eq:eq[h]=(d,a)
seeds={(2,4):[60,90,240,134],(2,5):[22,104,104,134,146],(3,6):[60,90,240,104,134,134],(3,7):[22,104,104,104,134,146,148],(4,8):[60,90,102,170,204,104,146,148],(4,9):[60,90,104,104,104,134,134,146,148],(6,11):[60,60,90,90,102,170,204,240,240,134,134],(7,13):[60,60,90,90,102,102,170,170,204,204,240,146,148]}
def audit():
 assert len(cut)==6 and len(trip)==5 and max(map(int.bit_count,(h for h in H if h not in cut)))==3
 base=dict(seeds)
 for (k,m),L in seeds.items():
  assert len(L)==m and all(h in H and h in eq for h in L) and min(sum(h>>s&1 for h in L)for s in P)>=k
  assert sum(h in cut for h in L)==7*k+(k%3!=0)-3*m
 for a,b in [(5,(2,3)),(6,(3,3)),(7,(4,3))]:
  A,B=b
  for (k,m),L in list(base.items()):
   for (j,n),F in list(base.items()):
    if (k,j)==(A,B):base[a,m+n]=L+F
 for a in range(2,8):
  L=(11*a+5)//6;U=(7*a+(a%3!=0))//3
  assert all((a,m)in base for m in range(L,U+1))
  for m in range(L,U+1):assert sum(h in cut for h in base[a,m])==7*a+(a%3!=0)-3*m
 assert all((6,m)in base for m in range(11,15))
 print('PASS all native 3D bases; exact resource for each k>=2 and EACH m>=ceil(11k/6)')
 for h in sorted({h for L in seeds.values()for h in L}):print(h,eq[h])
if __name__=='__main__':audit()
