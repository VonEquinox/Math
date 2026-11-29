from itertools import chain
from collections import Counter
def calc(n,a,s):
 x=[bool(s>>i&1)for i in range(n)]+[0];B=list(range(a,n+1));eta=x[a-1];u=sum(t-eta for t in x[:a-1]);v=sum(x[j]for j in B[:-1]);attached=list(zip(range(a-1),[a-1]*(a-1)))+list(zip(B[:-1],[B[-1]]*(len(B)-1)))
 star=sum(x[i]!=x[j] for i,j in attached);assert star==abs(u)+v
 fac=sum([u+v+2*eta==1,u-v+2*eta==1,-u+v-eta==1,u+v+eta==2]);h3=star+fac
 ed=list(chain.from_iterable(zip(t,t[1:]+t[:1])for t in (list(range(a)),B)));h2=sum(x[i]!=x[j]for i,j in ed);assert len(ed)==n+1
 return h2,h3
for n in range(3,12):
 for a in range(2,n):
  h=[calc(n,a,s)for s in range(1<<n)];q=(1<<a)-1
  assert h[0]==h[q]==(0,0) and all(x>=2 and y>=3 for i,(x,y)in enumerate(h)if i not in(0,q))
 print('PASS native dimension',n,'all two-side splits with at least 2 in each, pointwise direct two/triple upper')
print('PASS finite positive controls only; general proof uses the two charts and layer rules')
