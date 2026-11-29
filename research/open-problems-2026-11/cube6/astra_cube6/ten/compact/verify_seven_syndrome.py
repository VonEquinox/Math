"""Exact labelled ternary triangle parity-check; raw per-type placement coverage, no cut graph or floating solver."""
from orbit_excess import *
import random
E=[v for v in V if v.bit_count()==2];U=[v for v in V if v.bit_count()==3]
C=[tuple(sum(v.bit_count()==j and hit(a,v)for v in V)for j in (1,2,3))for a in A]
def moments(ax):
 return {w:sum(spectrum(a,w)for a in ax)for w in W4+W6}
def smom(types):
 sigs={(0,)*7}
 for i in types:
  item=tuple(spectrum(A[i],127^(1<<j))for j in range(7));orbit=set(itertools.permutations(item))
  sigs={tuple(sorted(a+b for a,b in zip(x,y)))for x in sigs for y in orbit}
 return sigs
def degrees(f,sbt,off):
 s,b,t=sbt;num=[off[127^(1<<i)]+f[127^(1<<i)]-b+s+t for i in range(7)]
 if any(x%2 for x in num):return None
 ds=[x//2 for x in num]
 if any(not(-b<=v<=s+t)for v in ds)or sum(max(0,v)for v in ds)>s+3*t or sum(max(0,-v)for v in ds)>2*b:return None
 return ds
def rawplans():
 for sp in [-1,6,7,8,9,10]:
  n=18-(sp>=0)
  for sep in itertools.combinations(range(n+5),5):
   z=(-1,)+sep+(n+5,);q=[z[i+1]-z[i]-1 for i in range(6)]+[int(sp==i)for i in range(6,11)]+[7]
   s,b,t=[sum(j[k]*y for j,y in zip(C,q))-v for k,v in enumerate((70,210,350))]
   if min(s,b,t)>=0:yield [i for i,g in enumerate(q[:11])if i!=5 for _ in range(g)],q[5],(s,b,t)
mat=[[int(e&u==e)for e in E]+[int(k==i)for k in range(35)]for i,u in enumerate(U)]
j=0
for i in range(21):
 k=next((k for k in range(j,35)if mat[k][i]%3),None)
 if k is None:continue
 mat[j],mat[k]=mat[k],mat[j];a=pow(mat[j][i],-1,3);mat[j]=[(v*a)%3 for v in mat[j]]
 for k in range(35):
  if k!=j and mat[k][i]:a=mat[k][i];mat[k]=[(u-a*v)%3 for u,v in zip(mat[k],mat[j])]
 j+=1
assert j==20 and all(not any(row[:21])for row in mat[j:])
P=[row[21:]for row in mat[j:]];nn=15;M=(1<<nn)-1
def sy(x):
 s=[sum(a*b for a,b in zip(row,x))%3 for row in P];return sum((v==1)<<i|(v==2)<<(i+nn)for i,v in enumerate(s))
def plus(x,y):
 a,b=x&M,x>>nn;c,d=y&M,y>>nn;e=M^a^b;f=M^c^d
 return ((e&c)|(a&f)|(b&d))|(((e&d)|(b&f)|(a&c))<<nn)
gen=[sy([int(j==i)for j in range(35)])for i in range(35)];shell=[{0}]
def reach(n):
 while len(shell)<=n:shell.append({plus(x,y)for x in shell[-1]for y in gen})
 return shell[n]
def target(f,sbt,off):
 s,b,t=sbt;de=degrees(f,sbt,off)
 if de is None:return None
 R=[off[127^u]+f[127^u]-b+s+t-2*sum(de[i]for i in range(7)if u>>i&1)for u in U]
 if any(x%4 for x in R):return None
 return sy([-x//4 for x in R])
off=dict.fromkeys(W4+W6,10)
def control():
 rng=random.Random(522311);a=[A[2],rng.choice(per[4])];h=16
 ys=a+[rng.choice(per[5])for k in range(h)]+[rng.choice(per[11]) for k in range(7)]
 g=[sum(hit(a,v)for a in ys)for v in V];es=[0]*len(V)
 for s,c in [(1,1),(2,8),(3,4)]:
  ids=[j for j,v in enumerate(V)if v.bit_count()==s]
  for _ in range(c):
   j=rng.choice([j for j in ids if es[j]<g[j]]);es[j]+=1
 B=[k-e for k,e in zip(g,es)];base={w:-sum(b*ch(w,v)for b,v in zip(B,V))for w in off}
 t=target(moments(a),(1,8,4),base)
 exact=sy([es[V.index(v)]for v in U]);assert t==exact and t in reach(4)
 print('PASS independently planted true 25-plane assignment; its actual triple surplus passes exactly its computed syndrome.')
def main():
 control();stats=[0,0,0];oc=0;killed=0
 for typ,h,sbt in rawplans():
  stats[0]+=1
  has=False
  for ff in smom(typ):
   f={127^(1<<i):v for i,v in enumerate(ff)}
   if degrees(f,sbt,off) is not None:has=True
  if not has:continue
  stats[1]+=1
  if all(i==4 for i in typ) and len(typ)in (2,3):continue
  stats[2]+=1;chosen=[]
  for axs in systems(typ):
   oc+=1;f=moments(axs);a=target(f,sbt,off)
   if a is None:continue
   killed+=1;assert a not in reach(sbt[2]);chosen.append(a)
  print('family',typ,'sbt',sbt,'geometric viable syndromes',len(chosen),'all fail full shell')
 assert stats==[18,6,5];print('symmetric root count',stats,'ordered colored systems',oc,'passed initial margins',killed,'shell sizes',[len(t)for t in shell])
 print('PASS seven cuts without previous sigma<=1 or triple surplus>=5 certificates: numeric per-layer catalog -> sixth degrees -> elementary one surviving main case + five exact ternary shells.')
if __name__=='__main__':main()
