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
def groupopts(E):
 pool=sorted(r for r in E if pc(r)in (4,6));G={p:[]for p in [P,J,C,C^Q]}
 for a in pool:
  if a in G:G[a].append((a,))
 for a,b in combinations(pool,2):
  if (a^b)in G:G[a^b].append((a,b))
 for Pat in ((P,P,C),(P,P,C^Q),(P,C,C^Q)):
  for gs in product(*(G[p]for p in Pat)):
   R=sum(gs,());j=len(R)
   if not (3<=j<=4 and len(set(R))==j and sum(pc(s)==6 for s in R)<=1):continue
   if gs[0]>gs[1] and Pat[0]==Pat[1]:continue
   yield Pat,gs
def physicals(E,g):
 h=[P,Q,C]
 nON=sum(map(len,g))-3
 if nON:
  cur=next(q[0]for q in g if len(q)==2)
  if cur in span(h):return None
  h.append(cur)
 for e in sorted(E):
  if e not in span(h):
   h.append(e)
   if len(h)==5:break
 assert len(h)==5
 W={}
 for x in range(4096):
  a=sum(pm(x&r)<<i for i,r in enumerate(h))
  if a not in W:W[a]=x
 assert len(W)==32
 return tuple(W[i]for i in range(32))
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
def avail_e5(E,bs):
 pass_groups=nseen=0
 for L,gs in groupopts(E):
  flat=sum(gs,());N=len(flat);nfree=7-N;groupcount=N-3;X=physicals(E,gs)
  if X is None:continue
  active=[set()for _ in flat];states=[]
  for p in (5,3,7): # bits P,Q,C: 101, 011,111
   o=[q for q,l in zip(gs,L)if pm(p&(1 if l==P else 3 if l==J else 4 if l==C else 6))]
   if len(o)!=(3 if p==5 else 2):continue
   for z in product(*o):
    s=p
    if groupcount:
     r0=next(q[0]for q in gs if len(q)==2)
     if r0 in z:s|=8
    states.append((s,tuple(flat.index(x)for x in z)))
  assert states
  allstates=[]
  for p in (5,3,7):
   obj=[(q,l)for q,l in zip(gs,L)];opt=[]
   for q,l in obj:
    v=pm(p&(1 if l==P else 3 if l==J else 4 if l==C else 6))
    opt.append(([q,()]if v==0 else [(r,)for r in q])if len(q)==2 else ([(q[0],)]if v else [()]))
   for z in product(*opt):
    u=sum(z,());s=p
    if groupcount and next(q[0]for q in gs if len(q)==2)in u:s|=8
    allstates.append((s,tuple(flat.index(x)for x in u),3 if p==5 else 2))
  packet=[list(row_opts(r,bs,X))for r in flat]
  if any(not v for v in packet):continue
  # On each slice, the unobserved free variables have a linear action on the extra edge coordinates.
  for C0 in (combinations_with_replacement(range(4),4)if groupcount==0 else ((0,)*(3-w)+(2,)*w for w in (2,3))):
   if groupcount==0:
    if len(set(C0)-{0})<2:continue
    v=sum((a&1)<<i for i,a in enumerate(C0));w=sum((a>>1)<<i for i,a in enumerate(C0))
    inE=[any(e==(1<<i)for e in (v,w,v^w))for i in range(4)]
    if sum(inE)>1:continue
   else:inE=[False]*3
   for a,b in (product(range(8),repeat=2)if groupcount==0 else ((8,b)for b in range(16))):
    nodes=[(s,inds,(s&7)+(pm(a&s)<<3)+(pm(b&s)<<4))for s,inds in states]
    req=[0]*N
    for _,inds,x in nodes:
     for j in inds:req[j]|=1<<x
    ch=[[t for t in choices if t[1]&need==need]for choices,need in zip(packet,req)]
    if any(not v for v in ch):continue
    nseen+=1
    for choices in product(*ch):
     if sum(q[0]for q in choices)>1:continue
     ok=True;ra=1-sum(q[0]for q in choices)
     costs={}
     for z in range(1<<len(C0)):
      ff=0;v=0;ex=False
      for k,bit in enumerate(C0):
       if z>>k&1:
        ff^=bit;v+=(12 if inE[k] else 9);ex|=not inE[k]
      costs[ff]=min(costs.get(ff,1000),v+(ra if ex else 0))
     for p,inds,dem in allstates:
      x=(p&7)+(pm(a&p)<<3)+(pm(b&p)<<4)
      for got,v in costs.items():
       y=x^(got<<3)
       val=v+sum(12 if choices[j][1]>>y&1 else 6 if choices[j][2]>>y&1 else 3 if choices[j][3]>>y&1 else 0 for j in inds)
       if val<12*dem:ok=False;break
      if not ok:break
     if ok:
      pass_groups+=1;return True,nseen
 return False,nseen
def main(fn):
 D=Counter();SE={}
 with gzip.open(fn,'rb')as f:
  N,=unpack('<i',f.read(4))
  for i in range(N):
   mu,k=unpack('<ii',f.read(8));S=unpack('<'+'H'*k,f.read(2*k));V=span((P,Q,*S))
   if C not in V or len(V)!=128:continue
   E=span(r for r in V if pc(r)==2)
   if len(E)!=32 or not all(r in E for r in (P,Q,C)):continue
   if not any(groupopts(E)):continue
   bs=partition(E);D[bs]+=mu
   SE[bs]=E
 ok=ng=0
 for i,bs in enumerate(sorted(D)):
  yes,n=avail_e5(SE[bs],bs);ng+=n
  if yes:ok+=D[bs]
  print(i,D[bs],int(yes),n,*[f'{m:x}'for m in bs],flush=True)
 print('TOTAL graph5 label',sum(D.values()),'partitions',len(D),'live',ok,'active alltruth charts',ng,flush=True)
main(sys.argv[1])
