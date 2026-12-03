"""Enumerate all 7-good linear image direction codes and all three raw quotient cosets.
Only stdlib; no true incidence is inferred merely from parity eligibility."""
from itertools import product, permutations
from functools import reduce
from operator import xor
EV={x for x in range(128) if x.bit_count()%2==0}
P=[tuple(sum(((i>>j)&1)<<v[j] for j in range(7)) for i in range(128)) for v in permutations(range(7))]
def spaces(d):
 v={(0,)}
 for i in range(d):v={tuple(sorted(set(y)|{z^x for z in y})) for y in v for x in EV-set(y)}
 return v
def orbits(v):
 out=[]
 while v:
  y=min(v);orb={tuple(sorted(pi[i] for i in y)) for pi in P};assert orb<=v
  v-=orb;out.append((y,len(orb)))
 return out
for k in (2,3,4):
 ys=spaces(7-k);nsp=len(ys);YY=orbits(ys)
 survivors=[];trials=0
 for yi,(Y,norb) in enumerate(YY):
  cos={tuple(sorted(i^j for j in Y)) for i in range(128)}; reps=sorted(z[0] for z in cos)
  cos={j:z for z in cos for j in z}
  for m in product(reps,repeat=3):
   if reduce(int.__or__,Y+m,0)!=127:continue # an identically ineligible real good plane is never true
   p=sum((u.bit_count()%2)<<j for j,u in enumerate(m))
   W=[cos[reduce(xor,(z for j,z in enumerate(m) if s>>j&1),0)] for s in range(8)]
   for l in range(4): # arbitrary leading mask L=l_A A+l_B B; no extra arithmetic constraints imposed
    trials+=1; good=0;bad=set();ok=True
    for s in range(8):
     a=s&1;b=s>>1&1;c=s>>2; pp=(s&p).bit_count()%2;qq=pp^((s&l).bit_count()%2)
     e=[z for z,val in zip((1,2,3),(a,b,a^b)) if not val]
     cap=(2-pp)*len(e)+(2-qq)*(not c);mi=Wmin=min(u.bit_count() for u in W[s])
     if mi+cap<4:ok=False;break
     if mi+cap==4:
      for u in W[s]:
       if u.bit_count()==mi:good|=u
      if pp==0:bad.update(e)
      if not c and qq==0:bad.add(4)
    if not ok:continue
    sp={0}
    for z in bad:sp|={r^z for r in sp}
    rk=len({frozenset(v^s for s in sp) for v in (0,4,p,4^p)}).bit_length()-1
    if k>2+rk:continue
    lower={2:6,3:9,4:12}[k] # W dimension at least 2,4,6
    if good.bit_count()>15-lower:continue
    survivors.append((yi,m,p,l,good,tuple(sorted(bad))))
 print("K",k,"direction spaces",nsp,"permutation representatives",len(YY),"tested",trials,"remain",survivors)
 if k==2:
  assert survivors==[(0,(0,0,65),0,0,127,(1,2,3,4)),(1,(0,0,33),0,0,127,(1,2,3,4)),(2,(0,0,17),0,0,127,(1,2,3,4))]
 else:assert not survivors
print("PASS. Only 2D K with A,B free in ker G and C=0 there; analytic contradiction in text.")
