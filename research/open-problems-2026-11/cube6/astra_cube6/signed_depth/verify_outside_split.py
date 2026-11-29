from verify_odd_smith import *
import random

def pos(q,N):
 Z=np.array([[1-2*(m>>j&1)for j in range(N)]for m in range(2**(N-1))],dtype=np.int16);r=q//2;et=np.array([z for z in Z[:2**(q-1),:q]if sum(z<0)%2==r%2 and sum(z)!=0]);C=np.array([Z[:,i]!=Z[:,j]for i,j in combinations(range(N),2)],dtype=np.int16).T;A=np.column_stack((C,Z[:,:q]@et.T==0));assert not A[0].any();A[0]=1;return A

def halfgraph(q,N):
 E=list(combinations(range(N),2));X=[e for e in E if e[-1]>=q];tri={(0,1),(0,2),(1,2)}
 def sec(F):
  G=set(F)
  for i in range(1,q):
   if sum(i in e for e in F)%2:G^={(0,i)}
  if len(G)%2:G^=tri
  assert len(G)%2==0 and all(sum(i in e for e in G)%2==0 for i in range(N))
  return G
 rng=random.Random(946+w(q,N));wc=0;last=set()
 for p in (range(1<<len(X))if len(X)<=12 else [rng.getrandbits(len(X))for _ in range(12000)]):
  F={e for j,e in enumerate(X)if p>>j&1}
  if any(sum(i in e for e in F)%2 for i in range(q,N)):continue
  assert sec(F)^sec(last)==sec(F^last);last=F;wc+=1
 print('split graph',q,N,'admissible test patterns',wc)
def w(a,b):return a*153+b

def main():
 for q,NN in [(6,[6,7,8]),(8,[8,9,10]),(10,[10])]:
  base={}
  for N in NN:
   A=pos(q,N);data={p:local(A,p,3)for p in [2,3,5,7]};print('q',q,'N',N,'positive Smith 2,3,5,7',data,flush=True)
   if N==q:base=data;continue
   extra=comb(N,2)-comb(q,2)-(N-q)
   for p in data:
    for v in range(1,5):assert data[p][v]==base[p][v]+(extra if p==2 and v==1 else 0)
 for q,N in [(3,5),(4,6),(7,10)]:halfgraph(q,N)
 print('PASS ambient direct-summand independent finite dimensional and graph controls.')
if __name__=='__main__':main()
