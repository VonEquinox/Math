"""Fixed-point modular test for optimal one-defect systems in augmented dimension."""
import itertools,numpy as np
from math import comb
from collections import defaultdict

def norm(n,good):
 out=[]
 for stars in itertools.combinations(range(2*n-1),n):
  sep=[-1]+list(stars)+[2*n-1];v=tuple(2+sep[i]-sep[i+1]for i in range(n+1))
  if good is None or v[good]>=0:out.append(v)
 return out
def perm(n,s,q,u,v,swap=False,good=None):
 pp=list(range(n+1));sides=([i for i in range(s)if i!=good],[i for i in range(s,n+1)if i!=good])
 if swap:return list(range(s,2*s))+list(range(s))
 for side,l in zip(sides,[u,v]):
  for j in range(l):
   g=side[j*q:(j+1)*q]
   for i,o in zip(g,g[1:]+g[:1]):pp[i]=o
 return pp
def test(n,s,q,good=None,gap=1):
 N=1<<n;M=np.arange(N,dtype='int64');E=(1<<s)-1;X=np.stack([(M>>i)&1 for i in range(n)],axis=1);ns=norm(n,good);out={}
 for a in range((s-(good is not None and good<s))//q+1):
  for b in range((n+1-s-(good is not None and good>=s))//q+1):
   if a==b==0:continue
   pp=perm(n,s,q,a,b,False,good);out[a,b]=check(pp,n,s,q,ns,X,gap)
 if q==2 and good is None and n+1==2*s:out['swap']=check(perm(n,s,q,0,0,True),n,s,q,ns,X,gap)
 return out
def check(pp,n,s,q,ns,X,gap):
 E=(1<<s)-1;full=(1<<(n+1))-1
 def pm(v):return sum(1<<pp[i]for i in range(n+1)if v>>i&1)
 points=[M for M in range(1,1<<n) if pm(M)in(M,M^full)];F=[c for c in ns if tuple(c[i]for i in pp)==c];V=np.array([[int(sum(c[i]for i in range(n) if M>>i&1)==1)for c in F]for M in points],dtype='int64');V=np.vstack((V,np.ones((1,len(F)),dtype="int64")));P=np.eye(len(points)+1,dtype='int64');i=0
 for j in range(len(F)):
  jj=np.flatnonzero(V[i:,j]%q)
  if not len(jj):continue
  t=i+jj[0];V[[i,t]]=V[[t,i]];P[[i,t]]=P[[t,i]];inv=pow(int(V[i,j]),-1,q);V[i]=V[i]*inv%q;P[i]=P[i]*inv%q
  z=V[:,j].copy();z[i]=0;V=(V-z[:,None]*V[i])%q;P=(P-z[:,None]*P[i])%q;i+=1
  if i==len(points)+1:break
 c=P[i:];ok=[(k,m)for k in range(q)for m in range(q)if not np.any(c@np.array([k+gap*(M==E)for M in points]+[m])%q)]
 return (len(points),len(F),ok)
if __name__=='__main__':
 for g in [None,0]:
  for q in [2,3]:print('mark',g,'q',q,test(7,4,q,g))
