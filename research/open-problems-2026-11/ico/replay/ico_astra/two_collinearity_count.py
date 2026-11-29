"""Finite direction-only necessary capacities for exactly two collinear triples. Distinct triples with two common projective points lie on same line and generate >=4 triples, so under exactly two they meet in 0 or 1."""
from itertools import combinations,product
from collections import Counter
def main():
 for m in range(7,12):
  for inter in (0,1):
   A=(0,1,2);B=(2,3,4)if inter else(3,4,5);U=set(A+B);rows={}
   for z in (0,1):
    G=Counter();mx=0
    for bars in combinations(range(1,11-z),m-1):
     e=(0,)+bars+(11-z,);n=[b-a for a,b in zip(e,e[1:])];sym=[set(A)-set(B),set(B)-set(A),set(range(m))-U]
     if any([n[i]for i in sorted(s)]!=sorted(n[i]for i in s)for s in sym):continue
     if any(z+sum(n[i]for i in t)>6 for t in (A,B)):continue
     # Orient each triple's positive cone all-plus. At most one common point, so the two independent sign choices can agree there.
     for p in product(*[range(h+1)for h in n]):
      q=[h-a for h,a in zip(n,p)];op=z+sum(a*b for a,b in zip(p,q));ts=[]
      for i,j,k in (A,B):ts.append(p[i]*p[j]*p[k]+q[i]*q[j]*q[k])
      s=op+sum(ts);mx=max(mx,s)
      if s>=10:G[(op,tuple(sorted(ts)))]+=1
    rows[z]=(mx,sorted(G))
   print('m',m,'intersection',inter,'zero0/zero1 (max, >=10 possible profiles)',rows)
   if m>=9:assert all(mx<10 for mx,q in rows.values())
   if m==8:assert not rows[1][1]and (not rows[0][1]if inter==0 else rows[0][1]==[(0,(2,8))])
   if m==7:assert not rows[1][1]
 print('PASS for all m>=9, at least three distinct collinear projective triples; m=8 only (intersection1,z=0,eight plus two three-slot capacities) survives this count.')
if __name__=='__main__':main()
