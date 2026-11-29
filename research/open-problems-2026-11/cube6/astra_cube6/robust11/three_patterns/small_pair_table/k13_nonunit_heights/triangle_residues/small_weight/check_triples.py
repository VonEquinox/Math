from pathlib import Path
from itertools import combinations
from collections import Counter
from functools import lru_cache
import sys,json
p=Path(__file__).resolve().parent;E=list(combinations(range(5),2));qs=[31^(1<<i)for i in range(5)];S=[tuple(i for i in range(5)if i!=j)for j in range(5)]
def co(n,k):
 if k==1:yield(n,);return
 for i in range(n+1):
  for z in co(n-i,k-1):yield(i,*z)
def comps(q,A):
 b=[(v-A)%3 for v in q];extra=A-sum(b)
 if extra<0 or extra%3:return
 for u in co(extra//3,5):
  a=[l+3*v for l,v in zip(b,u)];y=[(f-A-w)//3 for f,w in zip(q,a)]
  if min(y)>=0:yield a,y
@lru_cache(None)
def opts(j,y):
 r=[]
 for z in co(y,4):
  n=[0]*5
  for i,x in zip(S[j],z):n[i]=x
  f=tuple(n[i]+n[k] if j not in(i,k)else 0 for i,k in E);m=sum((x&1)<<i for i,x in enumerate(f));r.append((z,f,m))
 return r
def pack(c):return tuple(sum(c[i]for i in range(5)if s>>i&1)==1 for s in range(1,16))
def real(t,mass):
 H=[0,*t,0];H=[0 if s in(0,31)else t[min(s,31^s)-1]for s in range(32)];f=lambda q:sum((1-2*((s&q).bit_count()&1))*u for s,u in enumerate(H));q=[-f(x)for x in qs];F=[f((1<<i)|(1<<k))for i,k in E]
 if any(x%4 for x in q+F):return
 q=[x//4 for x in q];F=[x//4 for x in F]
 if min(q)<0 or sum(q)%3:return
 for A in range(min(q)+1):
  if 2*A>sum(q)//3:break
  for a,y in comps(q,A):
   d=[x-a[i]-a[k]+sum(v for j,v in enumerate(y)if j not in(i,k))for x,(i,k)in zip(F,E)]
   if any(x%2 for x in d):continue
   d=[x//2 for x in d];Y=sum(y)
   if any(x>sum(v for j,v in enumerate(y)if j not in(i,k))for x,(i,k)in zip(d,E))or 3*Y<sum(d):continue
   re=3*Y-sum(d)
   if re%2 or A+Y+re//2!=mass:continue
   g=[(i,w)for i,w in enumerate(y)if w];g.sort(key=lambda j:-j[1]);ng=len(g);end=[None]*(ng+1);end[ng]=({0},[0]*10)
   for k in range(ng-1,-1,-1):
    j,n=g[k];o=opts(j,n);par={l[2]for l in o};pa,mm=end[k+1];end[k]=({u^v for u in pa for v in par},[v+(n if j not in e else 0)for e,v in zip(E,mm)])
   sig=sum((z&1)<<i for i,z in enumerate(d));chosen=[]
   def rec(k,v,s):
    pa,mx=end[k]
    if not s in pa or any(m+z<lo for z,m,lo in zip(v,mx,d)):return
    if k==ng:
     x=[(n-l)//2 for n,l in zip(v,d)];assert min(x)>=0 and sum(x)==re//2
     deck=[[(-2 if k==i else 1)for k in range(5)]for i,n in enumerate(a)for _ in range(n)]
     deck += [[0 if i==j else -1 if i==o else 1 for i in range(5)]for j,z in chosen for o,n in zip(S[j],z)for _ in range(n)]
     deck += [[int(i in e)for i in range(5)]for e,n in zip(E,x)for _ in range(n)];assert len(deck)==mass and [sum(z)for z in zip(*(pack(c)for c in deck))]==list(t);return deck
    j,n=g[k]
    for out,f,pa in opts(j,n):
     chosen.append((j,out));rr=rec(k+1,[a+b for a,b in zip(v,f)],s^pa);chosen.pop()
     if rr:return rr
   r=rec(0,[0]*10,sig)
   if r:return r
def main():
 masses=list(map(int,sys.argv[1].split(',')));stats=Counter();w=Counter();f=p/('triple-witnesses-'+sys.argv[1]+'.jsonl')
 with f.open('w')as o:
  for l in(p/'holes-through5.tsv').open():
   m,v,n=map(int,l.split())
   if m not in masses:continue
   h=[v>>(4*i)&15 for i in range(15)];r=real([3*z for z in h],3*m);stats[m,bool(r)]+=1;w[m,bool(r)]+=n
   if r:o.write(json.dumps([m,v,n,h,r],separators=(',',':'))+'\n');o.flush()
 print('THREE-TEST COMPLETE S5 orbit and label own scale',stats,w,flush=True)
if __name__=='__main__':main()
