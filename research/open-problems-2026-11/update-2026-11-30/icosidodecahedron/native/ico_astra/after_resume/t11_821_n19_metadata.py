"""Start actual q16 19-shape (8,2,1) branch with all triangle/shape data.
This is a finite necessary cover certificate, not a completed branch."""
from real_rays import *
from original_eleven_cone_game import A
from native_global_balance_joint_exact import Gp
import json
from itertools import combinations
from collections import Counter
x=list(map(int,(P/'t11_grid_inputs.dat').read_text().split()))
n,z=x[:2];E0=x[2:62]
M=[x[62+7*i]for i in range(n)];R=[x[63+7*i]for i in range(n)]
assert len(set(M))==n==182
Q=json.loads((P/'q16_theta_ray_lift.json').read_text())
B=[a for a,b in Q['R']];lo=[q[-2]for q in Q['L']];hi=[q[-1]for q in Q['L']]
E=[(i,j)for j,s in enumerate(lo)for i in range(16)if s>>i&1];assert len(E)==84
marked={E.index((z[0],j)): j for i,j,z in Q['marks']};assert len(marked)==16
rt=[[]for _ in M]
TT=[];Cells=[]
for t in range(1,65536):
 js=[j for j,s in enumerate(hi)if t&s==t]
 if not js:continue
 b=0
 for i,a in enumerate(B):
  if t>>i&1:b|=a
 m=M.index(b)
 q=sum(1<<h for h,(i,j)in enumerate(E)if j in js and t>>i&1)
 tt_bits=sum(1<<h for h,l in enumerate(sorted(marked))if q>>l&1)
 assert tt_bits.bit_count()<=1
 tt=(t,tt_bits,q)
 rt[m].append(tt);TT.append(t);Cells.append(q)
assert len(TT)==110
print('q16-compatible original shapes',sum(bool(z)for z in rt), 'exact theta options per shape',dict(Counter(map(len,rt))),flush=True)
QG=json.loads((P/'t11_triangle_gamma_data.json').read_text())
S=tuple(map(tuple,data0()[0]));islot={s:i for i,s in enumerate(S)}
def move(m,g):return sum(1<<g[i]for i in range(len(g))if m>>i&1)
GG={}
for cp,pp in Gp:
  # exact physical row permutation, not a support-only substitute
  rp=[]
  for s in S:
   t=[None]*30
   for i,w in enumerate(s):t[cp[i]]=w
   rp.append(islot[tuple(t)])
  assert all(A[cp[j]][rp[i]]==A[j][i]for j in range(30)for i in range(32))
  for d,(o,g1,g2)in QG.items():
   d=int(d)
   if d.bit_count()!=3:continue
   t=move(d,cp)
   GG[t]=(tuple(sorted(move(a,rp)for a in g1)),tuple(sorted(move(a,rp)for a in g2)))
assert len(GG)==160
M0=sum(1<<j for j in marked)
F={d:(x,y,sum(1<<h for h,(_,j)in enumerate(E)if d>>j&1),sum(1<<h for h,l in enumerate(sorted(marked))if d>>marked[l]&1))for d,(x,y)in sorted(GG.items())}
(P/'t11_821_n19_metadata.json').write_text(json.dumps(dict(R=R,RT=rt,L=lo,H=hi,TT=TT,E=E,C=Cells,F=F,K=E0),separators=(',',':'))+'\n')
