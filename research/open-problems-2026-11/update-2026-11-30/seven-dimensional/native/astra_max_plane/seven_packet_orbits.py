"""Integer supercolumns whose OUTPUT, but not necessarily the individual sheets, is group-invariant.
Every hit is checked again at the native real cube. Does not impose a false symmetry on optimum.
"""
import itertools,sys,json,warnings,random
from math import comb
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from one_excess_symmetry import norm
from star_cover_witness import solve_mod
warnings.filterwarnings('ignore',message='Unrecognized options')
R=Path(__file__).parent/'certificate_examples'
def submask(U,t):
 for S in itertools.combinations([i for i in range(8)if U>>i&1],t):yield sum(1<<x for x in S)
def getgroup(g1,g2):
 def bperm(S,g):
  if g==1:return [S]
  if g==3 or g==4:return [S[t:]+S[:t]for t in range(len(S))]
  return list(itertools.permutations(S))
 a=list(range(4-g1%10,4));b=list(range(4,4+(g2%10)))
 if g1==0 or g2==0:raise ValueError()
 G=[]
 for u,v in itertools.product(bperm(a,g1),bperm(b,g2)):
  p=list(range(8))
  for i,j in zip(a,u):p[i]=j
  for i,j in zip(b,v):p[i]=j
  G.append(p)
 return G
def go(k,t,g1,g2,mode):
 m=(k*363+1)//140;G=getgroup(g1,g2);PP=np.array([[sum(1<<g[i]for i in range(8)if s>>i&1)for s in range(256)]for g in G],dtype='int64');ps=[];pt=set(range(1,128))
 while pt:
  r=min(pt);ps.append(r);pp=PP[:,r];pt-=set(np.minimum(pp,255^pp).tolist())
 S=set(norm(7,None));orb=[];B=[];obj=[];tags=[];sgn=[]
 def add(z,O,c,tag,penalty):
  if c<=m:
   id0=tuple(z)
   if id0 in cache:return
   cache.add(id0);orb.append(O);B.append(z);obj.append(c);tags.append(tag);sgn.append(penalty)
 cache=set()
 while S:
  a=min(S);O={tuple(a[i]for i in g)for g in G};S-=O;c=len(O)
  if c<=m:add([sum(sum(v[i]for i in range(7)if w>>i&1)==1 for v in O)for w in ps],('N',O),c,'U',sum(sum(z<0 for z in v)for v in O))
 bs=[json.loads(f.read_text()) for f in sorted(R.glob('packet[3-6]_*.json'))]
 C0=json.loads((R.parent.parent/'astra_cube6'/'cover-20-49-cyclic.json').read_text());bs+=[dict(n=6,k=20,e=0,m=49,E=0,planes=[dict(normal=[1-int(x)for x in c],mult=h)for c,h in C0.items()])]
 for P in bs:
  N=P['n']+1;s=P['E'].bit_count();e=P['e'];K=P['k'];cost=P['m']
  def canon(v,w):return (v,min(w,v^w))if s*2==N else (v,w)
  V={canon(v,w) for v in submask(255,N)for w in submask(v,s)}
  while V:
   v,w=min(V);O={canon(int(x),int(z))for x,z in zip(PP[:,v],PP[:,w])};V-=O;c=len(O)*cost
   if c>m:continue
   z=[sum(K*int((W&v)not in(0,v))+e*int((W&v)in(w,v^w))for v,w in O)for W in ps]
   add(z,('P',P,O),c,'P%d/%d:%d,%d'%(N-1,K,s,e),len(O))
 if mode>=10:
  from seven_orbit_repair import search
  search(k,G,PP,ps,B,orb,obj,tags,sgn,add,g1,g2);mode%=10
 Z=np.array(B,dtype='int64').T;Y=np.array([k+int(s==15)for s in ps],dtype='int64')
 for p in [2,3,5,7]:
  try:solve_mod(Z%p,Y%p,p,p)
  except AssertionError:print('bad lattice',k,g1,g2,p,flush=True);return
 if mode==0: o=np.zeros(len(orb))
 if mode==1:o=np.array(sgn,dtype='float')
 if mode==2:o=np.array([int(tag!='U') for tag in tags],dtype='float')
 if mode==3:o=np.array([int(tag=='U') for tag in tags],dtype='float')
 if mode==4:o=np.array([random.Random(i+123).randrange(100)/100 for i in range(len(orb))],dtype='float')
 print('start',k,g1,g2,mode,len(G),len(ps),len(orb),flush=True)
 result=milp(o,integrality=np.ones(len(o)),bounds=Bounds(0,[m//v for v in obj]),constraints=LinearConstraint(Z,Y,Y),options={'time_limit':t,'mip_rel_gap':1,'threads':1,'random_seed':29+mode,'presolve':True})
 if result.x is None:print('not found',k,g1,g2,mode,result.status,flush=True);return
 x=np.rint(result.x).astype('int64');assert not np.any(Z@x-Y);C=Counter();counts=Counter()
 for h,F,tag in zip(x,orb,tags):
  if not h:continue
  counts[tag]+=int(h)
  if F[0]=='M':
   C.update({a:int(h*w)for a,w in F[1].items()});continue
  if F[0]=='N':
   C.update({a:int(h)for a in F[1]});continue
  _,P,O=F;s=P['E'].bit_count();U=P['n']+1
  for v,w in O:
   if w.bit_count()!=s:w=v^w
   old=[i for i in range(U)if P['E']>>i&1]+[i for i in range(U)if not P['E']>>i&1]
   new=[j for j in range(8)if w>>j&1]+[j for j in range(8)if (v^w)>>j&1]
   for z in P['planes']:
    a=[0]*8
    for i,j in zip(old,new):a[j]=z['normal'][i]
    C[tuple(a)]+=int(h)*z['mult']
 assert sum(C.values())==m
 for s in range(1,128):assert sum(w for a,w in C.items()if sum(a[i]for i in range(7)if s>>i&1)==1)==k+(s==15)
 fname=R/('seven_singledefect_%d.json'%k);fname.write_text(json.dumps(dict(n=7,k=k,m=m,E=15,planes=[dict(normal=a[:7],mult=w)for a,w in sorted(C.items())]),separators=(',',':'))+'\n');print('SUCCESS',k,mode,g1,g2,m,len(C),counts,flush=True)
if __name__=='__main__':go(*map(int,sys.argv[1:]))
