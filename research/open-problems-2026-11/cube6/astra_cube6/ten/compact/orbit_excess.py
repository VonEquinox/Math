"""Root-price certificate for seven cuts without using the singleton/triple-budget theorems.
No graph, actual quartic shape multiplicities, or invariant-solution assumption. Summing exact row equations
over the color stabilizer gives nonnegative integer totals on point / four-mark orbits (a necessary condition).
"""
import sys,itertools,math,collections,time
from pathlib import Path
V=[v for v in range(1,128)if v.bit_count()<=3];W4=[v for v in range(128)if v.bit_count()==4];W6=[v for v in range(128)if v.bit_count()==6]
A=[(-4,1,1,1,1,1,1),(-3,0,1,1,1,1,1),(-2,-1,1,1,1,1,1),(-2,0,0,1,1,1,1),(-1,-1,0,1,1,1,1),(-1,0,0,0,1,1,1),(-3,-1,1,1,1,1,2),(-2,-2,1,1,1,1,2),(-3,-2,1,1,1,1,3),(-2,-1,0,1,1,1,2),(-1,-1,-1,1,1,1,2),(0,0,0,0,0,1,1)]
def hit(a,v):return sum(x for j,x in enumerate(a)if v>>j&1)==1
def ch(a,v):return (-1)**((a&v).bit_count())
def spectrum(a,w):return sum(ch(v,w)for v in V if hit(a,v))
per=[list(set(itertools.permutations(a)))for a in A]
family=[([2],17,(0,13,4)),([2,4],16,(1,8,4)),([2,2],16,(2,4,2)),([4,6],16,(0,9,0)),([4,7],16,(0,8,2))]
def systems(types):
 def rec(axes):
  if len(axes)==len(types):yield axes;return
  ty=types[len(axes)]
  if not axes:yield from rec([A[ty]]);return
  label=[tuple(a[j]for a in axes) for j in range(7)]
  for a in per[ty]:
   if any(a[i]>a[j] for i in range(7)for j in range(i+1,7)if label[i]==label[j]):continue
   yield from rec(axes+[a])
 yield from rec([])
def keygroups(points,axes):
 dd=collections.defaultdict(list)
 colors=sorted(set(zip(*axes)));lab=[colors.index(tuple(a[i]for a in axes))for i in range(7)]
 for v in points:dd[tuple(sum(1 for i in range(7)if v>>i&1 and lab[i]==j)for j in range(len(colors)))].append(v)
 return list(dd.values())
def instance(axes,h,b):
 P=keygroups(V,axes);G4=keygroups(W4,axes);G6=keygroups(W6,axes);n=len(P)+len(G4);rows=[]
 for j in range(3):rows.append(([int(o[0].bit_count()==j+1)for o in P]+[0]*len(G4),b[j]))
 rows.append(([0]*len(P)+[1]*len(G4),h))
 for i,U in enumerate(G4+G6):
  coeff=[sum(ch(o[0],w)for w in U)for o in P];rhs=10*len(U)+sum(spectrum(a,w)for a in axes for w in U)
  add=[24*int(i==j)for j in range(len(G4))]
  rows.append((coeff+add,rhs))
 return [(tuple((i,c)for i,c in enumerate(a)if c),rhs)for a,rhs in rows],[b[o[0].bit_count()-1]for o in P]+[h]*len(G4)
def ceildiv(a,b):return -((-a)//b)
def solve(rows,upper,cap):
 n=len(upper);nodes=0
 def go(lo,hi):
  nonlocal nodes;nodes+=1
  if nodes>cap:return 'OPEN'
  change=True
  while change:
   change=False
   for cs,target in rows:
    mn=mx=0;g=0
    for i,c in cs:
     a,b=(lo[i],hi[i])if c>0 else(hi[i],lo[i]);mn+=c*a;mx+=c*b
     if a!=b:g=math.gcd(g,abs(c))
    if not(mn<=target<=mx)or(g and(target-mn)%g):return None
    for i,c in cs:
     if lo[i]==hi[i]:continue
     a,b=(lo[i],hi[i])if c>0 else(hi[i],lo[i]);vmin=target-(mx-c*b);vmax=target-(mn-c*a)
     x,y=(ceildiv(vmin,c),vmax//c)if c>0 else(ceildiv(vmax,c),vmin//c)
     x=max(x,lo[i]);y=min(y,hi[i])
     if x>y:return None
     if (x,y)!=(lo[i],hi[i]):lo[i],hi[i]=x,y;change=True
  if lo==hi:return tuple(lo)
  i=min((i for i in range(n)if lo[i]<hi[i]),key=lambda i:(hi[i]-lo[i],i))
  for w in range(lo[i],hi[i]+1):
   x,y=lo.copy(),hi.copy();x[i]=y[i]=w
   z=go(x,y)
   if z is not None:return z
  return None
 z=go([0]*n,upper.copy());return z,nodes
def pre(axes,b):
 s,p,t=b;h=p-s-t;sig=[10+sum(spectrum(a,w)for a in axes)for w in W6]
 if any(abs(k)>sum(b)or(k-h)%2 for k in sig):return False
 d=[(k-h)//2 for k in sig]
 return sum(max(0,x)for x in d)<=s+3*t and sum(max(0,-x)for x in d)<=2*p and all(-p<=x<=s+t for x in d)
if __name__=='__main__':
 import argparse
 ap=argparse.ArgumentParser();ap.add_argument('--cap',type=int,default=20000);ap.add_argument('--family',type=int,default=-1);a=ap.parse_args()
 for j,(types,h,b)in enumerate(family):
  if a.family not in(-1,j):continue
  c=collections.Counter()
  for i,axs in enumerate(systems(types)):
   c['orbits']+=1
   if not pre(axs,b):continue
   c['sixth']+=1;rows,upper=instance(axs,h,b);y,n=solve(rows,upper,a.cap);status='UNSAT'if y is None else('OPEN'if y=='OPEN'else 'PASS');c[status]+=1;c['nodes']+=n
   print(j,i,status,n,len(upper),';'.join(','.join(map(str,v))for v in axs),flush=True)
  print('FAMILY',j,dict(c),flush=True)
