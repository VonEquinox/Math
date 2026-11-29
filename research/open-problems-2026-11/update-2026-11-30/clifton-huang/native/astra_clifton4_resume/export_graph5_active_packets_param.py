from collections import Counter,defaultdict
import sys
P,J=15,48;C=int(sys.argv[3],16)
def span(S):
 V={0}
 for x in S:
  if x not in V:V|={y^x for y in V}
 return V
def sig(b):return ((b&P).bit_count(),(b&J).bit_count(),(b&(P^J^4095)).bit_count())
def key(B):return tuple(sorted(map(sig,B)))
B0={};T=defaultdict(set)
for ln in open(sys.argv[1]):
 a=ln.split()
 if a[0]=='BLOCK':
  b=tuple(int(x,16)for x in a[3:]);k=key(b);assert k not in B0;B0[k]=b
 if a[0]=='KEEP':
  g=int(a[1]);p=a.index('/');rr=tuple(int(x,16)for x in a[2:p]);i,j=map(int,a[p+1:]);assert len(rr)==g
  T[k].add((i,j,rr))
assert len(B0)==15
Mu=Counter();pack=Counter()
for l in open(sys.argv[2]):
 id,mu,e,k,*s=map(int,l.split());assert e==5
 B,R=s[:7],s[7:];assert len(R)==k
 k0=key(B)
 if not T[k0]:continue
 p={};U=span([P,P|J,*R]);W=U|{v^C for v in U}
 if C not in U and ((C^P).bit_count()==4 or P in [b&P for b in B]):continue
 g0=0
 for v in W:
  if v.bit_count()==2:g0|=v
 t=12-g0.bit_count()
 for a,b in zip(sorted(B0[k0],key=lambda x:(sig(x),x)),sorted(B,key=lambda x:(sig(x),x))):
  for q in (P,J,4095^P^J):
   x=[i for i in range(12)if a&q&(1<<i)];y=[i for i in range(12)if b&q&(1<<i)];assert len(x)==len(y)
   p.update(zip(x,y))
 mp=lambda r:sum(1<<p[i]for i in range(12)if r>>i&1)
 L=[]
 for i,j,rr in sorted(T[k0]):
  g=len(rr);cap=16-g-2*(1+(C not in U))
  if (0,4,6,8,9,10,12,13,14,15,16,17)[t]>cap:continue
  if C==0x82c and (i+j)==4:continue  # central independent closure
  L.append((g,i,j,*map(mp,rr)))
  pack[(g,i+j)]+=1
 if not L:continue
 Mu[e]+=mu;print(id,mu,t,len(R),len(L),*R)
 for line in L:print(*line)
print('remaining labelled',dict(Mu),'graph packets',dict(pack),file=sys.stderr)
