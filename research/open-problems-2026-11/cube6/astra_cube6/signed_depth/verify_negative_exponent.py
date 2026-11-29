"""Independent all-r radial identity; exact attained 2-local demands, checked on native cuts and hit indicators."""
from math import comb,lcm,gcd
from fractions import Fraction as F
from itertools import combinations
import random,sys

def v2(a):return (a&-a).bit_length()-1

def inv(r,k):return F((-1 if k&1 else 1)*r,(2*r-1)*comb(2*r-2,r+k-1))
def ex(r):
 t=r.bit_count()-1;e=(r-1).bit_length()-v2(r)
 if not t:return 2
 if r%2:return max(e,t+min(t,3))
 return max(e,t+(2 if r%4==0 and t==1 else 3))
def geom(r):
 t=r.bit_count()-1;e=(r-1).bit_length()-v2(r);q=r*2;E=list(combinations(range(q),2));h=comb(q,r)//2;M=2**(q-2);Y=[F()]*len(E);data={};m=0
 if not t:
  Y=[F(1,4)]*len(E);yy=sum(Y);b=pow(h,-1,4);m=int(yy+M*F(b,4));return m,Y,{},F(b,4),None
 if ex(r)==e:
  lower=[k for k in range(r//2+1)if v2(inv(r,k).denominator)==e];k0=lower[0]
  # Fix any actual orientation mask, then choose odd masks at desired two distances to it.
  eta=((r+1)%2);a=eta^((1<<(r-2*k0))-1);b=eta^((1<<r)-1);assert a.bit_count()%2==b.bit_count()%2==1 and a!=b and r-2*k0!=r;data={a:1,b:-1};return m,Y,data,None,None
 if r%2:Y=[F(1,2**min(3,t))]*len(E)
 elif r%4==0 and t==1:Y=[F(1,4)]*len(E)
 else:
  b=((-r//2)%4) if r%4==2 else 1;assert b%2;ds=[F(1,8)+(F(b,2)if i==0 else 0)for i in range(q)];yy=sum(ds)/2;deg=[(q-4)*x+2*yy for x in ds];assert all(x.denominator==1 for x in deg)and sum(deg)%2==0;ss=[int(x)for x in deg];A=dict.fromkeys(E,0)
  for j in range(2,q):A[0,j]=ss[j];ss[0]-=ss[j]
  # The last pair desired integer remaining degrees ss[0],ss[1], total even; obtain difference via a triangle.
  v=(ss[0]-ss[1])//2;assert 2*v==ss[0]-ss[1];A[0,2]+=v;A[1,2]-=v;A[0,1]=ss[0]-v
  Y=[(ds[i]+ds[j]-A[i,j])/2 for i,j in E];assert list(map(sum,([y for e,y in zip(E,Y)if i in e]for i in range(q))))==ds
 U=(M//2-h)*sum(Y);assert U.denominator==1;data={1:int(U)};return m,Y,data,None,None
def check(r):
 q=2*r;h=comb(q,r)//2;M=2**(q-2);E=list(combinations(range(q),2));m,Y,data,f,_=geom(r);yy=sum(Y);den=lcm(*(v.denominator for v in Y));Yn=[int(v*den)for v in Y];edges=[(1<<i)|(1<<j)for i,j in E]
 def cut(z):return F(sum(a for a,b in zip(Yn,edges)if (z&b).bit_count()==1),den)
 etas=[s for s in range(2**(q-1))if s.bit_count()%2==(r+1)%2];ks=[inv(r,k)for k in range(-(r//2),r//2+1)];X=[]
 if f is not None:X=[f]*M
 else:
  for z in etas:
   b=sum(ks[(r-(z^u).bit_count())//2+r//2]*v for u,v in data.items());X.append(b-(r*yy-(2*r-1)*cut(z))/h)
 assert sum(X)+yy==m;d=lcm(den,*(a.denominator for a in X));assert v2(d)==ex(r),(r,d,ex(r));Xi=[int(a*d)for a in X];rng=random.Random(4404+r)
 # Rows chosen independently from actual signs; full through q=12.
 cells=range(2**(q-1))if q<=12 else [0,1,2,3,7,9,*rng.sample(range(2**(q-1)),256)]
 for z in cells:
  got=cut(z)+F(sum(a for a,e in zip(Xi,etas)if (z^e).bit_count()==r),d)
  if z.bit_count()%2==0:assert got==cut(z)and got.denominator==1
  elif f is None:assert got==data.get(z,0)+data.get(z^((1<<q)-1),0)
  else:assert got.denominator==1
 print('native signed integer target r=',r,'full or sampled point count',len(cells),'actual full rational denominator',d,'2-primary',2**ex(r))
def main():
 for r in range(3,101):
  for l in range(r//2+1):
   S=sum(F(comb(2*l,a)*comb(2*r-2*l,r-a),2)*inv(r,a-l)for a in range(2*l+1));assert S==int(l==0)
  e=(r-1).bit_length()-v2(r);assert max(v2(inv(r,k).denominator)for k in range(r//2+1))==e
 print('PASS native geometric radial product identity B B_inv=I, exact worst entry 2-denominator, for every r=3..100.')
 for r in (3,4,5,6,7,8):check(r)
 print('PASS planted lower 2-orders checked against literal dot-product hit matrices.')
if __name__=='__main__':main()
