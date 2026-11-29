"""Exclude the entire rank-six right residual shore for width 11 / native K5, for all real twelve height choices. Recomputes the 20 constraints (19 independent), all 352 possible extreme support rays by rank-adjacency, all 626 permitted rectangles, and the integer bound >11. Requires the three previously certified scalar-independent facts: rank(Y)=5 (unique affine case rank+=10), neither factor has ordinary rank5, and no fixed row may be singly generated."""
from pathlib import Path
from fractions import Fraction
from itertools import combinations
import json,sys,subprocess
from residual_screen import *
from native_graph_k5_rank4_local import null
p=Path(__file__).resolve().parent;t=p/'nativeGraph';P=json.load((t/'K5rank4_poly.json').open());K=json.load((t/'K5rank6RightGammaCertificate.json').open());G=json.load((t/'forced233699955_1.json').open());S=[[tuple(z)for z in r]for r in G['S']];fx=[i for i in P['Xrows']if i not in {v[0]for v in P['hinge_rows']}];w=[]
for r in reversed(S):
 if not w or matrix_rank(w+[r])>len(w):w.append(r)
assert len(w)==5;A=[]
for i in reversed(fx):
 j=list(reversed([k for k,q in enumerate(S[i])if q==O]));assert len(j)==6;rs=null([[r[k]for k in j]for r in w]);assert len(rs)==2
 for a in rs:
  u=[O]*30
  for k,z in zip(j,a):u[k]=z
  assert all(dot(u,r)==O for r in S);A.append(u)
assert matrix_rank(A)==19
cmd=f'{len(A)} 30\n'+'\n'.join(' '.join(f'{a} {b}'for a,b in r)for r in A)+'\n';src='/tmp/ico9sixpure/r4rnkDD';assert Path(src).exists();o=subprocess.run([src],input=cmd,capture_output=True,text=True,check=True).stdout.split();nr,_,_,*rays=map(int,o);assert nr==352 and set(rays)==set(K['rays']);F=(1<<30)-1;sup=[sum(1<<j for j,u in enumerate(row)if u!=O)for row in S];T={F}
for u in reversed(sup):T|={u&v for v in list(T)}
R=set()
for v in T:
 c=0
 for y in rays:
  if not y&~v:c|=y
 if c:R.add((sum(1<<i for i,u in enumerate(sup)if not c&~u),c))
assert len(R)==626 and R==set(map(tuple,K['rect']));loads={r:0 for r in R};TOT=0;cts={}
for weight,d,v in K['w']:
 assert weight>0
 if len(v)==4:
  i,j,k,l=v;assert d==2 and sign(sub(mul(S[i][j],S[k][l]),mul(S[i][l],S[k][j])))>0;val=lambda a,b:((a>>i)&(b>>j)&1)or((a>>k)&(b>>l)&1);ty='private-pair'
 elif v[0]<0:
  _,i=v;assert i in fx and d==2;val=lambda a,b:a>>i&1;ty='fixed-row double supplier'
 else:
  i,j=v;assert S[i][j]!=O and d==1;val=lambda a,b:(a>>i)&(b>>j)&1;ty='single'
 TOT+=int(weight)*d;cts[ty]=cts.get(ty,0)+1
 for r in R:
  if val(*r):loads[r]+=weight
cap=max(loads.values());assert (TOT,cap)==(K['sum'],K['capacity'])and TOT>11*cap;print('PASS all genuine real-parameter K5 candidates have right factor rank >=7; alternate 19-rank calibrated positive cone, 352 extreme rays, 626 maximal-by-closure source rectangles; exact weights',cts,'target demand',TOT,'> 11 x',cap,'=',11*cap,flush=True)
