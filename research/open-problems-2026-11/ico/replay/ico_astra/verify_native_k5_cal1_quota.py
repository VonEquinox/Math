"""Independent physical-orbit, coefficient-equation, rank-DD and integer demand replay for rank-one global calibration defect. Unsaved or unproved cases count as OPEN. Optional E mask args restrict the workload. Each type's rectangle is a conservative enlargement, including both hinges; strict use of a row is never inferred from mere compatibility."""
from pathlib import Path
from itertools import combinations
from fractions import Fraction as F
from collections import Counter
import tempfile,json,subprocess,sys
from residual_screen import *
from native_graph_k5_rank4_local import null
p=Path(__file__).resolve().parent;t=p/'nativeGraph';out=t/'cal1';X=json.load((t/'forced233699955_1.json').open());S=[[tuple(z)for z in r]for r in X['S']];G=json.load((t/'K5rank4_poly.json').open());h=G['axes'];fx=[i for i in G['Xrows']if i not in{k[0]for k in G['hinge_rows']}];assert len(h)==2 and len(fx)==10;B=[]
for r in reversed(S):
 if matrix_rank(B+[r])>len(B):B.append(r)
assert len(B)==5;AA=[]
for i in fx:
 J=list(reversed([j for j,v in enumerate(S[i])if v==O]));A=null([[r[j]for j in J]for r in B]);assert len(A)==2;W=[]
 for a in A:
  q=[O]*30
  for j,v in zip(J,a):q[j]=v
  W.append(q)
 AA.append(W)
assert matrix_rank(sum(AA,[]))==19
D0=json.load((out/'eligible.json').open());gr=json.load((out/'orbits.json').open());assert set().union(*(set(v)for v in gr.values()))==set(range(1,1024));J=X['columns'];norm=lambda r:tuple(div(z,next(x for x in r if x!=O))for z in r);rr=[norm(S[i])for i in fx];gp=[];actual={j for j in range(30)if X['m']>>j&1}
for l in(p/'eleven_native/H3target.dat').open():
 g=list(map(int,l.split()));
 if{g[x]for x in actual}!=actual:continue
 u=[J.index(g[j])for j in J];gp.append([rr.index(norm([r[k]for k in u]))for r in (S[i]for i in fx)])
assert len(gp)==20
for k,W in gr.items():
 M=int(k);assert min(W)==M and{sum(1<<u[j]for j in range(10)if M>>j&1)for u in gp}==set(W)
RR={int(k):matrix_rank([S[i]for j,i in enumerate(fx)if int(k)>>j&1])for k in gr};eligible={m for m in RR if RR[m]<=3 and m.bit_count()<=4};assert eligible==set(D0['eligible'])and len(eligible)==18 and sum(len(gr[str(i)])for i in eligible)==205
SUP=[sum(1<<j for j,y in enumerate(r)if y!=O)for r in S];hs=[(sum(1<<i for i,x in enumerate(SUP)if not SUP[k]&~x),SUP[k])for k in h];aa=sum(1<<i for i in range(24)if i not in h);full=(1<<30)-1
def gen(eq,allowed):
 inp=f'{len(eq)} 30\n'+'\n'.join(' '.join(f'{a} {b}'for a,b in v)for v in eq)+'\n';v=list(map(int,subprocess.run(['/tmp/ico9sixpure/r4rnkDD'],input=inp,capture_output=True,text=True,check=True).stdout.split()));nr,_,_,*ray=v;assert nr==len(set(ray));l={full}
 for i,u in reversed(list(enumerate(SUP))):
  if allowed>>i&1:l.update({q&u for q in l})
 R=set()
 for u in l:
  z=0
  for q in ray:
   if not q&~u:z|=q
  if z:
   i0=sum(1<<i for i,x in enumerate(SUP)if allowed>>i&1 and not z&~x)
   if i0:R.add((i0,z))
 return set(ray),R
A,R0=gen(sum(reversed(AA),[]),aa);assert len(A)==352 and len(R0)==625
allowed={int(a)for a in sys.argv[1:]}if len(sys.argv)>1 else eligible
for E in sorted(allowed):
 assert E in eligible;U=out/f'{E}.cone.json'
 if not U.exists():print('OPEN no cone yet',E,flush=True);continue
 Y=json.load(U.open());rc,rt=gen(sum([AA[i]for i in reversed(range(10))if not E>>i&1],[]),aa^sum(1<<j for i,j in enumerate(fx)if E>>i&1));assert (set(map(tuple,Y['c'])),set(map(tuple,Y['u'])),set(Y['rays']))==(R0,rt,rc)
 for m in range(5,9-RR[E]):
  ff=out/f'{E}_{m}.weighted.json'
  if not ff.exists():print('OPEN no basic weight',E,m,flush=True);continue
  D=json.load(ff.open());W=[*R0,*rt];n=len(R0);L=[0]*len(W);DM=0;fifteen=0
  for w,need,term in D['w']:
   assert w>0
   if len(term)==4:
    i,j,k,l=term;assert sign(sub(mul(S[i][j],S[k][l]),mul(S[i][l],S[k][j])))>0;cap=lambda a,b:bool((a>>i&b>>j&1)or(a>>k&b>>l&1));nd=2-sum(cap(*r)for r in hs)
   elif term[0]<0:
    _,i=term;assert i in fx;cap=lambda a,b:a>>i&1;nd=2;assert not any(cap(*r)for r in hs)
   else:
    i,j=term;assert S[i][j]!=O;cap=lambda a,b:a>>i&b>>j&1;nd=1-sum(cap(*r)for r in hs)
   assert need==nd>0;DM+=w*nd
   for v,r in enumerate(W):L[v]+=w*cap(*r)
  c0=max(L[:n]);u0=max(L[n:]);assert (DM,c0,u0)==(D['demand'],D['lc'],D['lu'])and DM>(9-m)*c0+m*u0;print('PASS actual calibrated/noncalibrated weighted',E,m,len(gr[str(E)]),DM,'>',(9-m)*c0+m*u0,flush=True)
