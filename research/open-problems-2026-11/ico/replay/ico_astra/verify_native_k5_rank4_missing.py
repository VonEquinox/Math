"""Independent integer weight recount for all 421 two-exception placements on the primal/polar intrinsic rank4 body. Exact alternative Q(phi) double description uses dimensions of active equation kernels, not enumeration/counting of intermediate face rays. All weights turn out to be single-cell occupancy or target occupancy 1 only: works in every outer dimension."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import subprocess,json,sys
from residual_screen import *
from native_graph_k5_rank4_local import null
p=Path(__file__).resolve().parent;T=p/'nativeGraph';C=json.load((T/'K5rank4_poly.json').open());M=[[tuple(z)for z in r]for r in C['matrix']];Z=json.load((T/'forced233699955_1.json').open());J=Z['columns'];E=C['truecols'];geom=[list(map(int,l.split()))for l in(p/'eleven_native/H3target.dat').open()];GP=[];source=Z['m'];norm=lambda row:tuple(div(q,next(a for a in row if a!=O))for q in row);N=list(map(norm,M));alls=tuple(map(int,sys.argv[1:]))or(0,1)
for g in geom:
 if {g[j]for j in range(30)if source>>j&1}!={j for j in range(30)if source>>j&1}:continue
 c=tuple(E.index(J.index(g[J[i]]))for i in E);s=tuple(N.index(norm([r[j]for j in c]))for r in M);assert sorted(s)==list(range(22))and sorted(c)==list(range(20));GP.append((c,s))
assert len(set(GP))==20
for side in alls:
 B=M if side==0 else list(zip(*M));m,n=len(B),len(B[0]);D={};groups=[]
 for j in range(n):
  I=[i for i,r in enumerate(B)if r[j]==O];A=null(list(zip(*(B[i]for i in I))));assert len(A)==len(I)-3
  for v in A:
   a=[O]*m
   for i,x in zip(I,v):a[i]=x
   assert all(dot(a,u)==O for u in zip(*B));groups.append((j,a))
 full=(1<<m)-1;sup=[sum(1<<i for i,r in enumerate(B)if r[j]!=O)for j in range(n)];meet={full}
 for s in reversed(sup):meet|={v&s for v in list(meet)}
 for a,b in combinations(range(n),2):
  orb={tuple(sorted((g[side][a],g[side][b])))for g in GP};rep=min(orb);D[rep]=orb
 assert sum(map(len,D.values()))==n*(n-1)//2;worst=None;rectno=0
 for rep,orb in sorted(D.items()):
  val=sum(1<<j for j in rep);proof=json.load((T/'r4Missing'/f's{side}d{val}.json').open());assert proof['s']==side and proof['d']==val and proof['L']==0;eq=[r for j,r in reversed(groups)if j not in rep];ct=f'{len(eq)} {m}\n'+'\n'.join(' '.join(f'{a} {b}'for a,b in v)for v in eq)+'\n'
  assert Path('/tmp/ico9sixpure/r4rnkDD').exists();res=subprocess.run(['/tmp/ico9sixpure/r4rnkDD'],input=ct,text=True,capture_output=True,check=True).stdout.split();nr,_,_,*rr=map(int,res);assert nr==len(set(rr))and set(rr)==set(proof['r']);K=set()
  for x in meet:
   y=0
   for a in rr:
    if a&~x==0:y|=a
   if y:K.add((y,sum(1<<j for j in range(n)if y&~sup[j]==0)))
  assert K==set(map(tuple,proof['R']));dem=0;listw=[]
  for w,d,pos in proof['w']:
   i,j=pos;assert w>0 and d==1 and 0<=j<n and(i==-1 or 0<=i<m and B[i][j]!=O);dem+=w;listw.append((i,j,w))
  cap=max(sum(w for i,j,w in listw if b>>j&1 and(i==-1 or a>>i&1))for a,b in K);assert dem==proof['sum']and cap==proof['load']and dem>9*cap;rectno+=len(K);u=Q(dem,cap);worst=u if worst is None else min(worst,u)
  print('alternate exact cone and integer demand PASS',side,rep,len(orb),'rays',len(rr),'rectangles',len(K),'strict',dem,'>',9*cap,flush=True)
 print('PASS side',side,'all physical pairs',sum(map(len,D.values())),'orbits',len(D),'true shape cone rectangles tested',rectno,'least verified integer ratio',worst,flush=True)
