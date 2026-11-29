"""Find a true 4x endpoint with explicitly directed smallest upper family a6,b0,c2,e3. The remaining variables are only real 311/2111/cuts. True witnesses are verified at all128. No extrapolation from failure in this symmetry."""
from pathlib import Path
import itertools,collections,math,sys,time,json,warnings
import numpy as np, scipy.optimize as so
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
warnings.filterwarnings('ignore');p=Path(__file__).resolve().parent;I=range(7);E=list(itertools.combinations(I,2));T=list(itertools.combinations(I,3));Q=list(itertools.combinations(I,4));R=sorted({tuple(1-u.count(i)for i in I)for u in itertools.combinations_with_replacement(I,5)});rid={r:i for i,r in enumerate(R)};grp=[(5,),(4,1),(3,2),(3,1,1),(2,2,1),(2,1,1,1),(1,)*5];fams=[[]for _ in grp]
for i,r in enumerate(R):fams[grp.index(tuple(sorted([1-z for z in r if z!=1],reverse=True)))].append(i)
RR=np.array(R,dtype=np.int64);bits=np.array([[int(s>>i&1)for i in I]for s in range(128)]);hit=(bits@RR.T==1).astype(np.int64);extra={(0,1):3,(0,4):2,(1,4):2,(3,4):2};tar=np.array([0 if s in (0,127)else 52+2*extra.get(tuple(i for i in I if (s if s.bit_count()<=3 else 127^s)>>i&1),0)for s in range(128)]);src=np.array([sum(1<<i for i in t)for t in [()]+E+Q+list(itertools.combinations(I,6))]);F=np.array([[1-2*((int(m)&s).bit_count()%2)for s in range(128)]for m in src],dtype=np.int64);W=F@hit;tt=F@tar
def perm(k):
 G=[]
 for qsw in (0,1):
  for nsw in range(1 if k=='q'else 2):
   z=list(I);z[0]=qsw;z[1]=1-qsw;z[5],z[6]=(6,5)if nsw else(5,6);G.append(z)
 return G
def solve(group,secs):
 G=perm(group);orbs=[];kind=[]
 for i,vs in enumerate(fams):
  S=set(vs)
  while S:
   r=min(S);o=sorted({rid[tuple(R[r][j]for j in g)]for g in G});S-=set(o);orbs.append(o);kind.append(i)
 low=[o for o,k in zip(orbs,kind)if k in(3,5,6)];upperE=[o for o,k in zip(orbs,kind)if k==4 and len(o)<=3];A=np.column_stack([W[:,o].sum(axis=1)for o in low]);keep=np.flatnonzero(np.max(np.abs(A),axis=1));E0=A[keep];div=np.gcd.reduce(abs(E0),axis=1);A0=E0//div[:,None];M=Matrix(A0.tolist());ix=list(M.T.rref()[1]);H=hermite_normal_form(M[ix,:]);Bi=H.inv();fac=math.lcm(*(int(v.q)for v in Bi));Hinv=np.array((Bi*fac).tolist(),dtype=np.int64);assert np.max(abs(Hinv))<10**6 and len(ix)==H.rows
 print('lookup',group,'true low orbit count',len(low),'real independent Fourier rank',len(ix),'signed coordinate denominator',fac,flush=True)
 five=[r for r in fams[0]if R[r][3]==-4]*4+[r for r in fams[0]if R[r][4]==-4]*2;assert len(five)==6
 pairs=[]
 for r,s in itertools.combinations_with_replacement(fams[2],2):
  uv=collections.Counter(tuple(sorted((R[x].index(-2),R[x].index(-1))))for x in (r,s))
  if any(x%2 for x in uv.values()):continue
  if any(sorted((rid[tuple(R[r][j]for j in g)],rid[tuple(R[s][j]for j in g)]))!=[r,s]for g in G):continue
  u=np.array([2,2,0,0,2,0,0])-((RR[[r,s]]==-2).sum(axis=0)-(RR[[r,s]]==-1).sum(axis=0))
  if (u<0).any()or(u%2).any():continue
  pairs.append(([r,s],u//2))
 Ez=np.array([np.bincount([R[r].index(0)for r in o],minlength=7)for o in upperE]);bins=collections.defaultdict(list)
 for n in (1,2,3):
  for z in itertools.combinations_with_replacement(range(len(upperE)),n):
   G1=sum((upperE[j]for j in z),[])
   if len(G1)==3:bins[tuple(Ez[list(z)].sum(axis=0))].append(G1)
 todo=[];st=collections.Counter()
 for cc,u in pairs:
  for ee in bins[tuple(u)]:
   st['native upper orbits']+=1;vv=cc+ee+five;vb=tt-W[:,vv].sum(axis=1)
   if any(vb[i]for i in range(len(vb))if i not in keep)or np.any(vb[keep]%div):continue
   b=vb[keep]//div
   if np.any((Hinv@b[ix])%fac):continue
   st['lower signed lattice pass']+=1;proj=(1+np.arange(len(ix))%7)
   if any(vb[i]>0 for i in range(22,57)):continue
   st['quartic nonpositive']+=1;todo.append((vv,b))
 print('rare branch',group,st,flush=True);rng=np.random.default_rng(18071);rng.shuffle(todo);size=np.array([len(o)for o in low]);lowkind=np.array([grp.index(tuple(sorted([1-z for z in R[o[0]]if z!=1],reverse=True)))for o in low]);
 for xsecs in secs:
  for ii,(vv,b)in enumerate(todo):
   eq=A0[ix];bb=b[ix];st['LP tried']+=1
   cn=rng.random(len(low))*size*.001+size*(rng.random(7)[lowkind])if xsecs>0.2 else np.zeros(len(low));lim=[117//len(o)for o in low];sol=so.milp(cn,integrality=np.ones(len(low)),bounds=so.Bounds(0,lim),constraints=so.LinearConstraint(eq,bb,bb),options={'threads':1,'time_limit':xsecs,'node_limit':300,'mip_rel_gap':1.})
   if sol.x is None:continue
   v=np.rint(sol.x).astype(np.int64);c=np.bincount(vv,minlength=462)
   for o,n in zip(low,v):c[o]+=n
   if c.min()<0 or c.sum()!=128 or not np.all(hit@c==tar):continue
   jt={'scale':4,'rows':[(r,int(n))for r,n in zip(R,c)if n],'group':group,'native high rows':[R[r]for r in vv]};(p/'h5-endpoint-scale4-fixedhigh.json').write_text(json.dumps(jt,separators=(',',':')));print('PASS full original128 scale4, 128 planes actual',group,ii,'upper',vv,'low selected',sum(c>0),flush=True);return True
  print('completed positive probes',group,xsecs,len(todo),'no physical yet',flush=True)
 return False
for g in ['four','q']:
 if solve(g,[.08,.4,1.8]):break
