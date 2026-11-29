"""Eight exterior slots when exactly three actual source vertices lie on the residual line. Enumerate every signed 2D cyclic quotient with each multiplicity <=3 (5D slice cap). Two independent determinant vs ordered alternation counts. At least two mixed directions forced by one-full theorem and the physical no-singleton-stress lemma."""
from itertools import product,combinations
from collections import Counter

def allcharts(n,m):
 if m==0:
  if n==0:yield []
  return
 for t in range(1,min(3,n-m+1)+1):
  for a in range(t+1):
   for w in allcharts(n-t,m-1):yield [(a,t-a)]+w
def run():
 st=Counter()
 for m in range(3,9):
  for a in allcharts(8,m):
   g=sum(v*w>0 for v,w in a)
   if g<2:continue
   p=sum(v*w for v,w in a);t=sum(a[i][0]*a[j][1]*a[k][0]+a[i][1]*a[j][0]*a[k][1]for i,j,k in combinations(range(m),3));N=3+p+t
   pts=[(s,s*(i+1))for i,y in enumerate(a)for s,u in zip((1,-1),y)for _ in range(u)];det=lambda v,w:v[0]*w[1]-v[1]*w[0];p1=sum(det(v,w)==0 and v[0]*w[0]<0 for v,w in combinations(pts,2));t1=0
   for v,w,z in combinations(pts,3):
    e=[det(v,w),det(w,z),det(z,v)];t1+=all(x>0 for x in e)or all(x<0 for x in e)
   assert (p1,t1)==(p,t);st[g,m,p,t]+=1
 print('full signed planar catalog with at least two genuinely mixed kernel directions, raw charts',sum(st.values()),'by max available slice vertices per #mixed',[(g,max(3+p+t for h,m,p,t in st if h==g))for g in sorted({x[0]for x in st})],flush=True)
 for lb in (16,17,18,19):
  can={g:sorted({(m,p,t,3+p+t)for h,m,p,t in st if h==g and 3+p+t>=lb})for g in sorted({z[0]for z in st})};print('lower',lb,'exact surviving numerical necessities',can,flush=True)
 print('PASS two signed-planar circuit count methods on all fixed-three-line-slot charts. Counts are upper bounds on actual geometric vertices, not sufficient constructions.',flush=True)
if __name__=='__main__':run()
