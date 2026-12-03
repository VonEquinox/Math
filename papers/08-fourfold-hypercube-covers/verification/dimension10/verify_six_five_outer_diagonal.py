"""Independent §156 check: form the true original jet, differentiate on the physical
long-coordinate axis, THEN evaluate its free-coordinate double section (no surrogate).
Compare the 2 inner/outer mixed coefficients and every applicable outer pure coefficient."""
from fractions import Fraction as F
from itertools import combinations,product
from random import Random
from verify_six_five_common_cross import e3b,solve,q
rng=Random(156017);D=7
def dot(a,z,k=1):return sum(x*y**k for x,y in zip(a,z))
def par(x):return x.numerator*pow(x.denominator,-1,2)%2
def e2(x):return sum(x[i]*x[j] for i,j in combinations(range(6),2))
def diffjet(rows,z,h):
 # w_X changes only first (physical) coordinate, exactly. Good polynomial H1,H2,H3
 # with H2,H3 products of distinct random integral linear forms.
 w=F(16,U[0]);d=lambda a,k=1:k*a[0]*w*z[0]**(k-1)
 v=[dot(a,z)for a in rows];s=[dot(a,z,2)for a in rows]
 t=[d(a) for a in rows];dt=[d(a,2)for a in rows]
 H=[dot(a,z)for a in h];HD=[d(a)for a in h];h1,h1d=H[0],HD[0]
 h2,h2d=H[1]*H[2],HD[1]*H[2]+HD[2]*H[1]
 h3d=sum(HD[i]*H[j]*H[k] for i,j,k in ((3,4,5),(4,3,5),(5,3,4)))
 return (h3d-h2d*sum(v)-h2*sum(t)+h1d*(e2(v)-sum(s))+
         h1*(sum(t[i]*v[j] for i in range(6) for j in range(6) if i!=j)-sum(dt))
       -2*sum(d(a,3) for a in rows)+sum(dt[i]*v[j]+s[i]*t[j] for i in range(6)for j in range(6)if i!=j)
       -sum(t[i]*v[j]*v[k] for i in range(6) for j,k in combinations([j for j in range(6)if j!=i],2)))
def add(x,y):return [a+b for a,b in zip(x,y)]
def lift(t):
 z=[0,0,*t];z[1]=-F(dot(N,z),N[1]);z[0]=-F(dot(U,z),U[0]);return z
sl=[]
for c2,c3,c4,c5,k2,k4,k5,k6 in product((1,5),(3,7),(3,7),(2,6),range(0,8,2),range(1,8,2),range(0,8,2),(0,4)):
 C=(1,c2,c3,c4,c5,0);K=(0,k2,1,k4,k5,k6);I=sum(C)*sum(K)-dot(C,K)
 if I%4 or any(z%8 for z in e3b(C,K)):continue
 sl.append((C,K))
nr=0;ni=0
def rand():return rng.randrange(-5,6)
for it in range(160):
 C,K=rng.choice(sl);C=[c+(0 if i==0 else 8*rand()) for i,c in enumerate(C)];K=[k+(0 if i in(0,2)else 8*rand())for i,k in enumerate(K)]
 U=[1+2*rand(),1+2*rand(),1+2*rand(),1+2*rand(),4*rand(),2+4*rand(),2+4*rand()]
 N=[0,1+2*rand(),2*rand(),1+2*rand(),2*rand(),2*rand(),2*rand()]
 h=[[rand()for i in range(D)]for j in range(6)];h[0][4]*=2
 V=[0,0]+[rand()for i in range(5)]
 H=[0,0,F(rand(),2),F(rand(),2),rand(),F(1+2*rand(),2),F(1+2*rand(),2)]
 o=[[F(int(i==j)) for i in range(5)]for j in range(5)];d=[lift(t)for t in o]
 b,c=solve(C,K,4,4);B,Cc=solve(C,K,5,4)
 y=[0,0]+[b*V[i+2]+B*H[i+2]+dot(h[0],d[i])+4*rand()for i in range(5)]
 p=[0,0]+[c*V[i+2]+Cc*H[i+2]+dot(h[0],d[i])+4*rand()for i in range(5)]
 R=[[0]*D,y,[0]*D,p,V,H];rows=[[F(C[i]*U[j],16)+F(K[i]*N[j],8)+R[i][j]for j in range(D)]for i in range(6)]
 t=d[2];assert par(dot(h[0],t))==0
 fn=lambda z:diffjet(rows,z,h)
 for j in (0,1):
  mixed=fn(add(t,d[j]))-fn(t)-fn(d[j])
  assert par(mixed)==par(t[j]/2), (it,j,mixed,t[j]);nr+=1
 if not par(t[0]/2) and not par(t[1]/2):
  assert par(fn(t))==par(F(U[4],4));ni+=1
print(f'PASS: direct full physical long derivative, {nr} exact two-coordinate mixed checks; {ni} applicable pure-coordinate diagonal checks.')
