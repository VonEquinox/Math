"""Integer-checkable Farkas on the exact corrected triple equations H(T)+D_T+E_T=k+r_T+3z_T. Negative only after independent integer column dot products, no interpretation of numerical solver status alone."""
from itertools import combinations,combinations_with_replacement
from math import gcd,lcm
from fractions import Fraction
from pathlib import Path
from collections import Counter
import numpy as np,sys,json,hashlib,warnings,random
from scipy.optimize import linprog
from scipy.sparse import csc_matrix,hstack,vstack
warnings.filterwarnings('ignore');p=Path(__file__).resolve().parent;I=range(7);P2=list(combinations(I,2));P3=list(combinations(I,3));N=[(5,),(4,1),(3,2),(3,1,1),(2,2,1),(2,1,1,1),(1,)*5];rows=sorted({tuple(1-r.count(i)for i in I)for r in combinations_with_replacement(I,5)});ty=lambda r:N.index(tuple(sorted([1-x for x in r if x!=1],reverse=True)));cols=[];tyall=[]
for r in rows:
 t=ty(r);s=[int(x==1)for x in r];e=[int(r[i]+r[j]==1)for i,j in P2];h=[int(sum(r[i]for i in T)==1)for T in P3];m=[int(t in (3,4)and all(r[i]<=0 for i in T))for T in P3];cols.append([int(t==j)for j in range(7)]+s+e+[a+b for a,b in zip(h,m)]+m+[0,0]);tyall.append(t)
X=np.array(cols,dtype=np.int64).T;assert X.shape==(107,462);ids={l.split()[0]:tuple(map(int,l.split()[1:]))for l in(p/'degrees-wide.jobs').read_text().splitlines()};roots=[]
for s in (p/'native1-cap27.log').read_text().splitlines():
 if not s.startswith('leaf '):continue
 w=[0]*35
 for x in s.split()[5:]:
  tt,v=map(int,x.split(':'));w[P3.index((tt//100,tt//10%10,tt%10))]=v
 roots.append((hashlib.sha256(s.encode()).hexdigest(),w))
def typed_vector(k,h,counts):
 a,b,c,d,e,y,z=counts;T=10*c+4*d+12*e+12*y+20*z-35*k;return T+d+e
def model(k,h,counts,raw,qe):
 target=typed_vector(k,h,counts);v=target-sum(raw);assert v>=0 and v%3==0;fuel=v//3
 maybe=[j for j,r in enumerate(rows)if counts[tyall[j]] and(fuel or tyall[j]not in(3,4)or raw[P3.index(tuple(i for i in I if r[i]<=0))]>0)]
 A=[X[:,j]for j in maybe];b=[*counts,*([k]*7),*([k]*21),*[k+v for v in raw],*raw,fuel,1]
 def add(d):
  v=np.zeros(107,dtype=np.int64)
  for j,w in d:v[j]=w
  A.append(v)
 for v,e in enumerate(P2):
  if qe==-1 or v!=qe:add([(14+v,-1)])
  if qe==-1 or v==qe:add([(14+v,k-h),(106,1)])
 for t in range(35):
  add([(70+t,1)])
  if fuel:add([(35+t,-3),(70+t,-3),(105,1)])
 M=np.array(A,dtype=np.int64).T;assert len(b)==M.shape[0];return M,np.array(b,dtype=np.int64)
def check(k,h,cs,raw,qe,want=False):
 M,b=model(k,h,cs,raw,qe); opt={'threads':1,'presolve':True};F=csc_matrix(M)
 z=linprog(np.zeros(M.shape[1]),A_eq=F,b_eq=b,bounds=(0,None),method='highs',options=opt)
 if z.success:return (None,0)
 d=linprog(b,A_ub=-F.T,b_ub=np.zeros(F.shape[1]),bounds=(-1,1),method='highs',options=opt)
 if not d.success or d.fun>=-1e-8:return (None,-1)
 def ck(y):
  if max(abs(j)for j in y)*20000 > 2**62:return None
  t=np.array(y,dtype=np.int64);v=M.T@t;vv=b@t
  if v.min()<0 or vv>=0:return None
  g=0
  for k in y:g=gcd(g,abs(k))
  return [int(v//g)for v in y]
 for scale in (1,2,3,4,5,6,10,12,15,20,24,30,40,60,90,120,180,240,420,840,2520):
  y=ck(np.rint(d.x*scale).astype(int).tolist())
  if y is not None:return (y,1)
 fv=[Fraction(float(u)).limit_denominator(100000)for u in d.x];l=1
 for w in fv:l=lcm(l,w.denominator)
 y=ck([int(l*w)for w in fv])
 return (y,int(y is not None)or -1)
if __name__=='__main__':
 ids0=sys.argv[1].split(',');cap=int(sys.argv[2]);probe=sys.argv[3]if len(sys.argv)>3 else 'full';rng=random.Random(92725)
 for id in ids0:
  k,h,*cs=ids[id];T=typed_vector(k,h,cs);org=[(x,r)for x,r in roots if (T-sum(r))%3==0 and sum(r)<=T];rng.shuffle(org);tails=Counter();ar=[]
  for x,r in org[:cap]:
   y,st=check(k,h,cs,r,-1);tails['allq '+str(st)]+=1
   if st==1:ar.append((x,-1,y));continue
   if probe=='q':
    for q in range(21):
     y,st=check(k,h,cs,r,q);tails['nativeHole '+str(st)]+=1
     if st==1:ar.append((x,q,y))
  print(id,'sumW',T,'tested',min(len(org),cap),'exact-dual-types',dict(tails),flush=True)
  (p/f'raw-farkas-{id}.json').write_text(json.dumps(ar,separators=(',',':')))
