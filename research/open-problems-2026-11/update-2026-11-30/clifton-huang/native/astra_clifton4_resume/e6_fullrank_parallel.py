"""Exact necessary graph-5 screening in full-rank 00QQ, allowing arbitrary embeddings of the free good modes."""
from collections import Counter
from functools import cache
from itertools import combinations,combinations_with_replacement,product
from struct import unpack
from pathlib import Path
import gzip,sys
P,Q,J,C=15,63,48,0x82c
def pc(x):return x.bit_count()
def pm(x):return pc(x)%2
def span(s):
 V={0}
 for r in s:
  if r not in V:V|={r^u for u in V}
 return V
def partition(E):
 bs=[];w=0
 for i in range(12):
  if w>>i&1:continue
  m=sum(1<<j for j in range(12)if i==j or (1<<i|1<<j)in E);w|=m;bs.append(m)
 return tuple(bs)
@cache
def row_opts(r,bs,X):
 opts=[]
 if pc(r)==4:
  raw=[[0]*12,[],[]] # unused
  for j in range(12):
   if not r>>j&1:continue
   a=[int(r>>i&1)for i in range(12)];a[j]=-1;opts.append((0,a))
  for j in range(12):
   if r>>j&1:continue
   a=[int(r>>i&1)for i in range(12)];a[j]=-2;opts.append((1,a))
 else:
  for j,k in combinations((j for j in range(12)if r>>j&1),2):
   a=[int(r>>i&1)for i in range(12)];a[j]=a[k]=-1;opts.append((1,a))
 ans=set()
 for t,a in opts:
  B=[tuple(j for j in range(12)if b>>j&1 and a[j])for b in bs]
  if sum(bool(b) for b in B)>3:continue
  F=H=L=0
  for i,x in enumerate(X):
   mass=[sum(a[j]*(-1 if x>>j&1 else 1)for j in b)for b in B]
   z=[v for v in mass if v];l=len(z);assert l<=3
   if l==0:F|=1<<i
   if l==2 and abs(z[0])==abs(z[1]):H|=1<<i
   if l==3 and max(map(abs,z))*2==sum(map(abs,z)):L|=1<<i
  if F:ans.add((t,F,H,L))
 return ans

patterns=[(P,P,w)for w in (P,J,C,C^Q)]+[(P,C,C^Q)]
def groupopts(E):
 pool=sorted(r for r in E if pc(r)in (4,6));G={p:[] for p in [P,J,C,C^Q]}
 for k in (1,2,3):
  for z in combinations(pool,k):
   q=0
   for r in z:q^=r
   if q in G and sum(pc(r)==6 for r in z)<=1:G[q].append(z)
 for L in patterns:
  for gs in product(*(G[p]for p in L)):
   R=sum(gs,());j=len(R)
   if not (3<=j<=5 and len(set(R))==j and sum(pc(s)==6 for s in R)<=1):continue
   if gs[0]>gs[1] and L[0]==L[1]:continue
   yield L,gs
def codex(E,g,cin):
 J0=sum((r[:-1] for r in g),());k=len(J0)
 if len(span([P,Q,C,*J0]))!=1<<(3+k):return None
 basis=[P,Q,*([C]if cin else []),*J0]
 for e in sorted(E):
  if e not in span(basis):
   basis.append(e)
   if len(basis)==6:break
 X={}
 for x in range(4096):
  z=sum(pm(x&r)<<i for i,r in enumerate(basis))
  if z not in X:X[z]=x
 assert len(X)==64
 known=[1,2,*([4]if cin else []),*[1<<(3+i)for i in range(k)]]
 return tuple(X[i]for i in range(64)),known,J0
def trials(known,k,cin):
 nF=4-k;nD=6-len(known);su=3+k
 lo=[sum(u for j,u in enumerate(known)if h>>j&1)for h in range(1<<len(known))]
 if cin:
  for col in combinations_with_replacement(range(1<<nD),nF):
   rv=[sum((m>>i&1)<<j for j,m in enumerate(col))for i in range(nD)];S=span(rv)
   if len(S)!=1<<nD:continue
   ai=[1<<h in S for h in range(nF)]
   if sum(ai)>2-k:continue
   bb=[u<<su for u in rv]
   yield col,ai,tuple(tuple(x^y for x,y in zip(bb,q))for q in product(lo,repeat=nD))
 else:
  assert k==2 and nD==nF==2
  H=[4|(1<<su),4|(1<<(su+1)),3<<su]
  for h in H:
   for j in H:
    if h==j:continue
    bb=[h,j];col=[(h>>i&1)|((j>>i&1)<<1)for i in range(su,su+2)]
    yield col,[False,False],tuple(tuple(x^y for x,y in zip(bb,q))for q in product(lo,repeat=nD))
def check(E,bs):
 cin=C in E;nc=0
 for L,gs in groupopts(E):
  rr=sum(gs,());q=codex(E,gs,cin)
  if q is None:continue
  X,kn,act=q;N=len(rr);by=[list(row_opts(r,bs,X))for r in rr]
  if any(not x for x in by):continue
  cells=[];mins=[]
  for p,D in [(5,3),(3,2),(7,2)]:
   sweeps=[]
   for z,l in zip(gs,L):
    elig=pm(p&(1 if l==P else 3 if l==J else 4 if l==C else 6))
    sweeps.append([u for j in range(elig,len(z)+1,2)for u in combinations(z,j)])
   for vv in product(*sweeps):
    r=sum(vv,());b=p+sum((8<<i)*int(a in r)for i,a in enumerate(act));ids=tuple(rr.index(m)for m in r)
    cells.append((b,ids,D))
    if len(ids)==D:mins.append((b,ids))
  for cols,inE,templates in trials(kn,len(act),cin):
   cost={}
   for m in range(1<<len(cols)):
    f=0;c=0;extra=False
    for i,z in enumerate(cols):
     if m>>i&1:f^=z;c+=(12 if inE[i] else 9);extra|=not inE[i]
    B=cost.setdefault(f,[100,100]);B[0]=min(B[0],c);B[1]=min(B[1],c+int(extra))
   for b in templates:
    basis=kn+list(b);tab={r:sum(pm(r&t)<<i for i,t in enumerate(basis))for r,_,__ in cells};R=[0]*N
    for r,ii in mins:
     for i in ii:R[i]|=1<<tab[r]
    Ch=[[x for x in a if x[1]&q==q]for a,q in zip(by,R)]
    if any(not a for a in Ch):continue
    nc+=1
    for z in product(*Ch):
     rare=sum(x[0]for x in z)
     if rare>1:continue
     passed=True
     for r,ii,d in cells:
      for u,c in cost.items():
       h=tab[r]^(u<<len(kn));v=c[1-rare]+sum(12 if z[i][1]>>h&1 else 6 if z[i][2]>>h&1 else 3 if z[i][3]>>h&1 else 0 for i in ii)
       if v<12*d:passed=False;break
      if not passed:break
     if passed:return True,nc
 return False,nc
def main(fn):
 D=Counter();Egs={};cen=Counter();orbs=0
 with gzip.open(fn,'rb')as f:
  N,=unpack('<i',f.read(4))
  for idx in range(N):
   mu,k=unpack('<ii',f.read(8));S=unpack('<'+'H'*k,f.read(k*2));V=span((P,Q,*S))
   if C not in V or len(V)!=128:continue
   E=span(r for r in V if pc(r)==2)
   if len(E)!=64 or P not in E or not any(groupopts(E)):continue
   bs=partition(E);z=next(r for r in V if r not in E);w=sum(pm(z&b)for b in bs);assert w in (4,6)
   cen[w,C in E]+=mu
   if w==6:continue
   key=tuple(sorted(tuple(sum(1 for j in range(12)if B>>j&1 and ((P>>j&1)+2*(Q>>j&1)+4*(C>>j&1))==t)for t in range(8))for B in bs))
   D[key]+=mu;Egs[key]=(bs,E);orbs+=1
 print('graph6 prior constraints by z, C in E:',dict(cen),len(D),flush=True)
 ok=nn=0
 from concurrent.futures import ProcessPoolExecutor,as_completed
 with ProcessPoolExecutor(max_workers=4) as pp:
  jobs={pp.submit(check,Egs[key][1],Egs[key][0]):(i,key) for i,key in enumerate(sorted(D))}
  for f in as_completed(jobs):
   i,key=jobs[f];bs,_=Egs[key];yes,n=f.result();nn+=n
   if yes:ok+=D[key]
   print(i,D[key],int(yes),n,*[f'{m:x}'for m in bs],flush=True)
 print('TOTAL graph6 label',sum(D.values()),'partitions',len(D),'live',ok,'active alltruth charts',nn,flush=True)
if __name__=='__main__':main(sys.argv[1])
