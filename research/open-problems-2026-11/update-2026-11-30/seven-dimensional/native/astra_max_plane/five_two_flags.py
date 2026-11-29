"""Exact rational affine coefficient flags of the two red orbits for the S5 invariant quintic.
Exploratory calculation: test the full x-independent conormal graded subsystem, not all 79 candidates."""
import sympy as sp, numpy as np,sys
from itertools import combinations,product
from math import comb
z=sp.symbols('z');q=sp.symbols('h q2 q3 q4 q5');h,*qq=q
r=sp.Rational(1,3);Q=h*(z**5-z**4)+qq[0]*z**3-qq[1]*z**2+qq[2]*z-qq[3]
def M(L):return sp.Matrix([[l.expand().coeff(x) for x in q] for l in L])
A=M([h]+[sp.diff(Q,z,j).subs(z,r)/sp.factorial(j) for j in (3,2,1,0)]);wa=[0,1,2,3,4]
B=M([h,sp.diff(Q,z,2).subs(z,1)/2,sp.diff(Q,z).subs(z,1),Q.subs(z,-1),Q.subs(z,1)]);wb=[0,1,2,2,3]
W=sp.Matrix([1,sp.Rational(10,25),sp.Rational(10,125),sp.Rational(5,625),sp.Rational(1,3125)])
E=sp.eye(5);Aw=A.inv()[:,0];Bw=B.inv()[:,0];wt=(0,2,3,4,5)
def space(a,b,d):
 L=[A.inv()[:,i] for i in range(5) if wa[i]<a]+[B.inv()[:,i] for i in range(5) if wb[i]<b]+[E[:,i] for i in range(5) if wt[i]>d]
 return (sp.Matrix.hstack(*L).T if L else sp.zeros(0,5)).nullspace()
def bi_basis():
 Ys=[]
 for t in range(8,1,-1):
  for a in range(1,5):
   b=t-a
   if not 1<=b<=3:continue
   for u in space(a,b,5):
    if sp.Matrix.hstack(*[v for v,_,_ in Ys],u).rank()>len(Ys):Ys.append((u,a,b))
 assert len(Ys)==3
 X=[]
 for d in range(3,6):
  for v in space(1,1,d):
   if sp.Matrix.hstack(*X,v).rank()>len(X):X.append(v)
 assert len(X)==3
 Y=sp.Matrix.hstack(*[v for v,_,_ in Ys]);X=sp.Matrix.hstack(*X);C=sp.linsolve((X,Y[:,0]))
 Change=sp.Matrix.hstack(*[sp.Matrix(list(sp.linsolve((X,Y[:,j])))[0]) for j in range(3)])
 return Ys,X,Change
def solve(h,k,D,p,Ys,X,Change):
 sh=[(a,b,h-a-b) for a in range(h+1) for b in range(h-a+1)];ix={u:i for i,u in enumerate(sh)}
 cols=[u for u in sh if all(sum(i*j[t] for i,j in zip(u,Ys))>=k for t in (1,2))]
 bad=[u for u in sh if sum(i*j for i,j in zip(u,(3,4,5)))>D]
 if not cols:return 0,False
 A=np.zeros((len(bad),len(cols)),dtype=np.int32);bi={u:i for i,u in enumerate(bad)}
 def mod(c):return int(c.p)*pow(int(c.q),-1,p)%p
 T=np.array([[mod(Change[i,j]) for j in range(3)] for i in range(3)],dtype=int)
 base=[[1]+[0]*h for i in range(3)]
 # coeff evaluation in the ambient X variables at X2=1; fixed homogeneity h.
 for j,u in enumerate(cols):
  cur=np.zeros((h+1,h+1),dtype=np.int64);cur[0,0]=1
  for s,n in enumerate(u):
   for _ in range(n):
    nxt=T[2,s]*cur;nxt[1:]+=T[0,s]*cur[:-1];nxt[:,1:]+=T[1,s]*cur[:,:-1];cur=nxt%p
  A[:,j]=[cur[v[0],v[1]] for v in bad]
 # RF elimination with source white row via basis.
 white=np.array([np.prod([pow(mod(v.dot(W)),j,p) for (v,_,_),j in zip(Ys,u)])%p for u in cols],dtype=np.int32)
 def rk(A):
  A=A.copy();m=0
  for j in range(A.shape[1]):
   I=np.flatnonzero(A[m:,j])
   if not len(I):continue
   s=m+int(I[0]);A[[s,m]]=A[[m,s]];v=A[m]*pow(int(A[m,j]),-1,p)%p
   A[m+1:]=(A[m+1:]-A[m+1:,j,None]*v)%p;m+=1
   if m==len(A):break
  return m
 dim=len(cols)-rk(A);act=rk(np.vstack((A,white)))>len(cols)-dim
 print('h',h,'cols',len(cols),'bad',len(bad),'ker',dim,'white?',act,flush=True)
 return dim,act
if __name__=='__main__':
 k,D,p=map(int,sys.argv[1:]);Y,X,C=bi_basis();print('red orders and white',[(a,b,v.dot(W)) for v,a,b in Y],'change=',C,flush=True)
 for h in range((k+1)//2,D//3+1):solve(h,k,D,p,Y,X,C)
