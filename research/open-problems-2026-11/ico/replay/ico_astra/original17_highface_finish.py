"""Finish 22 actual projective points and two full real projective pencils. Partition each pencil by *all physical endpoint score differences*, even those not selected as cone facets, and by every native defect hyperplane. Test all boundaries and all open intervals. Endpoint equivalence via complete 32-facet zero sets, and width by matching native edges to incident endpoints, not by the original component-sum implementation."""
from original17_restrict_highfaces import *
from functools import cmp_to_key,reduce,lru_cache
from math import lcm,gcd
from itertools import combinations
def sm(v):return tuple(map(sum,zip(*v)))
def pm(a,b):return a[0]*b[0]+a[1]*b[1],a[0]*b[1]+a[1]*b[0]+a[1]*b[1]
def dt(a,b):return sm(pm(x,y)for x,y in zip(a,b))
def plus(a,b):return(a[0]+b[0],a[1]+b[1])
def minus(a,b):return(a[0]-b[0],a[1]-b[1])
def sg(z):
 a,b=z;t=2*a+b
 if not b:return (t>0)-(t<0)
 if not t or (t>0)==(b>0):return (b>0)-(b<0)
 u=t*t-5*b*b;return ((t>0)-(t<0))*((u>0)-(u<0))
def integer(v):
 den=lcm(*(Fr(i).denominator for z in v for i in z));V=[(int(a*den),int(b*den))for a,b in v];g=gcd(*(abs(i)for z in V for i in z));return tuple((a//g,b//g)for a,b in V)
def can(v):return tuple(div(a,next(z for z in v if z!=O))for a in v)
def go():
 f=iter((h/'original_double_0_1_2_3_native.dat').read_text().splitlines());d=int(next(f));I=[];W=[]
 parse=lambda v:tuple(zip(v[::2],v[1::2]))
 for j in range(d):I.append(parse(list(map(int,next(f).split()))))
 N=int(next(f));assert N==26
 for z in range(N):
  s,n=map(int,next(f).split());rows=[]
  for k in range(n):c,*v=map(int,next(f).split());rows.append((c,parse(v)))
  W.append((s,rows))
 @lru_cache(None)
 def metric(v):
  if any(dt(a,v)==O for a in I):return -1 # real slope fails to have all four true defects
  P=[]
  for raw,rows in W:
   Z=[(m,dt(q,v))for m,q in rows];a=sorted(Z,key=cmp_to_key(lambda a,b:sg(minus(a[1],b[1]))));lo,hi=a[0][1],a[-1][1];assert sg(minus(hi,lo))>0;P.append(tuple((s,reduce(int.__or__,[m for m,z in Z if z==q],raw))for s,q in enumerate((lo,hi))))
  M={}
  def augment(i,seen):
   for u in P[i]:
    if u in seen:continue
    seen.add(u)
    if u not in M or augment(M[u],seen):M[u]=i;return True
   return False
  return 4+sum(augment(i,set())for i in range(26))
 Z=json.loads((h/'original17_highface_candidate_spaces.json').read_text());W1=set();occ=Counter();op=Counter();rays=Counter();seen=set()
 for i,z in enumerate(Z):
  H=[[tuple(map(Fr,q))for q in v]for v in z];B=[integer(b)for b in ker(H)]
  if len(B)==1:
   v=can(B[0]);q=metric(integer(v));occ[q]+=1
   if 0<q<=17:W1.add(v)
   continue
  assert len(B)==2;F=set()
  edges=[tuple(minus(a,b)for a,b in zip(x,y))for _,rows in W for (_,x),(_,y)in combinations(rows,2)]
  for form in [*edges,*I]:
   a,b=map(lambda x:dt(form,x),B)
   if b!=O:F.add(div((-a[0],-a[1]),b))
  fs=sorted(F,key=cmp_to_key(lambda a,b:sg(minus(a,b))));J=[minus(fs[0],(1,0)),*(tuple(Fr(u,2)for u in plus(a,b))for a,b in zip(fs,fs[1:])),plus(fs[-1],(1,0))] if fs else [(0,0)]
  def vec(t):return can(tuple(plus(a,pm(t,b))for a,b in zip(*B)))if t is not None else can(B[1])
  for t in J:
   v=vec(t);w=metric(integer(v));op[w]+=1;assert w<0 or w>17,(i,t,w,'WHOLE OPEN INTERVAL')
  for t in [*fs,None]:
   v=vec(t);w=metric(integer(v));rays[w]+=1
   if 0<w<=17:W1.add(v)
  print('complete real pencil',i,'all strict crossing endpoints',len(fs)+1,'all finite/projective open segments checked',len(J),'native metric marks',rays,'open intervals',op,flush=True)
 assert len(W1)==1;v=next(iter(W1));want=((1,0),(-1,-1),(-1,-1),(2,0),(-2,-2));assert v==can(want);graph=json.loads((h/'original_17_vertices_witness.json').read_text());V=graph['target_coefficients'];E=[tuple(i for i,r in enumerate(V)if r[j]!=['0','0'])for j in range(30)if j not in graph['defect']];assert len(E)==26 and all(len(e)==2 for e in E);nodes=set(x for e in E for x in e);assert len(nodes)==13 and min(sum(i in e for e in E)for i in nodes)>=2;nn=sorted(nodes)
 for rm in range(1,1<<len(nn)):
  r={u for i,u in enumerate(nn)if rm>>i&1};assert sum(bool(r&set(e))for e in E)>len(r)
 print('PASS every REAL arbitrarily scaled four-defect slope in D=(0,1,2,3) yielding at most seventeen source vertices is the ONE exact line',v,'twenty-two isolated candidates',occ,'boundary',rays,'open',op,'and all8191 nonempty omitted endpoint subsets violate17. Thus any such width17 real height embedding uses the same 17 rays; no eleven-vertex outer can pass this D4 slice because its xc is 12.',flush=True)
if __name__=='__main__':go()
