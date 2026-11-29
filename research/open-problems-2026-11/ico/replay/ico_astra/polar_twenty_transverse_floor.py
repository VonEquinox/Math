"""Count all signed rank-two transverse quotient patterns compatible with the physically verified threshold |T|>=20. In particular two actual kernel sources force >=4 remaining unoriented transverse lines. No positivity of unused markings, and no sufficiency of a circuit count is asserted."""
from itertools import combinations
from collections import Counter
def pats(n,m,l):
 if not m:
  if n==0:yield ()
  return
 for t in range(1,min(l,n-m+1)+1):
  for a in range(t+1):
   for r in pats(n-t,m-1,l):yield((a,t-a),)+r
def main():
 for z in (0,1,2):
  for m in(1,2,3):
   h=Counter()
   for W in pats(11-z,m,6-z):
    p=sum(a*b for a,b in W);g=sum(a*b>0 for a,b in W)
    if g<2 or p<(4 if z==0 else 3):continue
    x=[(s,(i+1)*s)for i,w in enumerate(W)for s,k in zip((1,-1),w)for _ in range(k)]
    det=lambda a,b:a[0]*b[1]-a[1]*b[0]
    c=sum(a[0]*b[0]<0 and det(a,b)==0 for a,b in combinations(x,2));t=0
    for a,b,d in combinations(x,3):
     u=[det(a,b),det(b,d),det(d,a)];t+=all(k>0 for k in u)or all(k<0 for k in u)
    assert c==p and t==sum(W[i][0]*W[j][1]*W[k][0]+W[i][1]*W[j][0]*W[k][1]for i,j,k in combinations(range(m),3));h[z+p+t]+=1
   print('true-kernel slots',z,'distinct projective transverse lines',m,'admissible raw signed patterns',sum(h.values()),'max possible true four-section vertices',max(h,default=0),flush=True)
   if m<=2:assert max(h,default=0)<=15
   if z==2 and m==3:assert max(h)==19
 print('PASS the actual >=20 threshold excludes all three-line transverse configurations with two true kernel slots, and all <=2-line ones for every z. For z<=1, a three-line branch is not claimed excluded.',flush=True)
if __name__=='__main__':main()
