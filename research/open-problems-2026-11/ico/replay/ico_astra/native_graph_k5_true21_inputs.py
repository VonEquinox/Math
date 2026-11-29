"""Reconstruct true arc faces, source cones, projective label diagrams and every
injective placement of truly disturbed fixed facets on opposite circuits.
File atlas masked by *actual* source/target rows only, no rationality of factors."""
from native_graph_k5_cal2_support_atlas import *
from native_graph_k5_rank4_local import null
from itertools import permutations
from fractions import Fraction
from residual_screen import matrix_rank
from collections import Counter
import json,subprocess
D=t/'cal2';q0=json.load((D/'true21Catalog.json').open());QF=[v for v in orbits if v.bit_count()in(2,3)];vrows=P['Xrows'];m={a:(b,tuple(map(F,c)))for a,b,_,c in P['hinge_rows']};base=[SS[x]if x not in m else sum(1<<j for j in range(30)if sub(S[x][j],mul(m[x][1],S[m[x][0]][j]))!=O)for x in range(24)];assert base[13]==base[15];fn=Path('/tmp/ico9sixpure')
poss=sorted({v for M in QF for v in range(1024)if not v&~M});L={u:raycone(u)for u in poss}
basis=[]
for i in(6,22,18,1,13,0,3,*range(24)):
 if matrix_rank(basis+[S[i]])>len(basis):basis.append(S[i])
assert len(basis)==5;eq=null(basis);msg=f'{len(eq)} 30\n'+'\n'.join(' '.join(f'{a} {b}'for a,b in row)for row in eq)+'\n';a=subprocess.run([fn/'r4dd'],input=msg,text=True,capture_output=True,check=True).stdout.split();r,_,_,*K=map(int,a);assert r==len(K)
with(D/'true21Geometry.dat').open('w')as f:
 print(*H,file=f);print(*fixed,file=f);print(*SS,file=f);print(*base,file=f);print(len(K),*K,file=f);print(len(L),file=f)
 for k,I in L.items():print(k,len(I),*I,file=f)
 print(len(q0),file=f)
 for q,C in q0:print(len(C),*C,file=f)
jobs=[]
for k,(q,C)in enumerate(q0):
 src=[(i,j)for i,(a,b)in enumerate(q)for j,n in((1,a),(-1,b))for u in range(n)];C2=[(j,src[(v&-v).bit_length()-1][0])for j,v in enumerate(C)if v.bit_count()==2]
 for E in QF:
  Q0=[j for j in range(10)if E>>j&1];s=len(Q0)
  for A0 in permutations(C2,s):
   A=[i for i,d in A0];di=[d for j,d in A0]
   if len(set(di))<2:continue
   drops=[sum(1<<f for f,g in zip(Q0,di)if d!=g)for d,_ in src];req=[next((v for f,v in zip(Q0,A)if f==i),-1)for i in range(10)]
   for share in(0,1):
    n=22-share
    if len(C)<n:continue
    jobs.append((k,E,share,*req,*drops))
with(D/'true21Cases.dat').open('w')as f:
 for j,rr in enumerate(jobs):print(j,*rr,file=f)
print('PASS K row-space ray count',len(K),'Gamma physical masks',len(L),'area models',len(q0),'true source/target/axial cases',len(jobs),Counter((r[1].bit_count(),r[2])for r in jobs),flush=True)
