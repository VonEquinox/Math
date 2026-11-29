from itertools import product,combinations
from fractions import Fraction as F
E=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
ec=[next(i for i,x in enumerate(E)if not(set(x)&set(e)))for e in E];Tr=[[i for i,x in enumerate(E)if j not in x]for j in range(4)]
# Enumerate all integers neg only clipped to 0 or -1 of the right parity; no real constraint is lost.
for y in range(5):
 nt=ni=back=0
 for v in product(range(2),repeat=3):
  p=(0,*v)
  if sum(p)%2!=y%2:continue
  odd=[(p[i]+p[j])%2 for i,j in E];L=[list(range(-o,y+1,2))for o in odd];actual=[[x[i]+x[j]for i,j in E]for x in product(range(y+1),repeat=4)if sum(x)==y and all((x[i]+x[j]-r)%2==0 for (i,j),r in zip(E,odd))]
  for s in product(*L[1:]):
   d=(0,*s);oct=[x[0]for x in actual if all(a>=b for a,b in zip(x[1:],s))]
   good=[r for r in range(-2*y-4,y+1)if all(((r,*s)[i]+(r,*s)[j]<=y)for i,j in enumerate(ec))and all(sum((r,*s)[j]for j in h)<=2*y for h in Tr)]
   if good and y:
    U=min(y,y-s[4],2*y-s[0]-s[2],2*y-s[1]-s[3]);assert U==max(good)
    assert oct and max(oct)==U-(U-odd[0])%2;back+=1
   for R in L[0]:
    if R in good:
     nt+=1;ni+=bool(oct and max(oct)>=R)
 if y:assert nt==ni
 want=[(4,1),(32,32),(167,167),(476,476)]
 if y<4:assert (nt,ni)==want[y]
 print('single quartet',y,'fractional+lattice, physical',nt,ni,'max-interface checks',back)
for t in (2,4,6):
 N=2+2*t
 # Twice the fractional solution vs twice the signed lattice solution
 left=[];right=[];expected={}
 def put(rows,S,wt):rows.append((tuple(S),wt))
 def q(u,v,a,b,own):return [(x,-1 if x==own else 1)for x in(u,v,a,b)]
 def xy(i,j):return[(i,1),(j,1)]
 for j in range(t):
  u,v,a,b=0,1,2+2*j,3+2*j
  put(left,q(u,v,a,b,u),2);put(left,xy(u,a),2)
  for i,k in((v,a),(a,b),(u,b)):put(left,xy(i,k),1)
  put(right,q(u,v,a,b,a),2)
  for i,k in((u,a),(v,a),(a,b)):put(right,xy(i,k),2)
 put(right,xy(u,v),-t)
 ct=0
 for S in range(1<<N):
  def val(rows):return sum(n for c,n in rows if sum(a for i,a in c if S>>i&1)==1)
  v=val(left);assert v==val(right) and v%2==0;ct+=1
 print('PASS actual signed = fractional at all augmented points',ct,'petals',t,'integer doubled')
